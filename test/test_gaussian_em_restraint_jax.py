import IMP
import IMP.core
import IMP.atom
import IMP.algebra
import IMP.isd
import IMP.bayesianem
import IMP.test
import numpy as np
try:
    import jax
    import IMP.jax
except ImportError:
    jax = None


def create_random_gaussians(m, num, rad_scale=1.0):
    ret = []
    for n in range(num):
        std = np.random.random_sample(3) * 4 + 0.5
        center = np.random.random_sample(3) * 10 - 5
        rot = IMP.algebra.get_random_rotation_3d()
        trans = IMP.algebra.Transformation3D(rot, center)
        shape = IMP.algebra.Gaussian3D(IMP.algebra.ReferenceFrame3D(trans),
                                       std ** 2)
        p = IMP.Particle(m)
        IMP.core.Gaussian.setup_particle(p, shape)
        IMP.atom.Mass.setup_particle(p, 1.0 / num)
        IMP.core.XYZR.setup_particle(p).set_radius(max(std) * rad_scale)
        ret.append(p)
    return ret


def get_covariance(p):
    return np.asarray(IMP.core.Gaussian(p).get_global_covariance())


def get_overlap(p1, p2):
    """Reference implementation of IMP::isd::score_gaussian_overlap"""
    c = get_covariance(p1) + get_covariance(p2)
    v = (np.asarray(IMP.core.XYZ(p2).get_coordinates())
         - np.asarray(IMP.core.XYZ(p1).get_coordinates()))
    mass12 = IMP.atom.Mass(p1).get_mass() * IMP.atom.Mass(p2).get_mass()
    return (mass12 / np.sqrt((2. * np.pi) ** 3 * np.linalg.det(c))
            * np.exp(-0.5 * v.dot(np.linalg.solve(c, v))))


def reference_score(model_ps, density_ps, scale, density_cutoff, slope):
    """Reference implementation using exact cutoffs (the C++ restraint
       uses a close pair container which may include some pairs beyond
       the cutoff)"""
    from scipy.special import gammaln
    eps = 1e-10
    nd = len(density_ps)
    dd = [sum(get_overlap(p1, p2) for p2 in density_ps)
          for p1 in density_ps]
    dm = [sum(get_overlap(pm, pd) for pm in model_ps
              if IMP.core.get_distance(IMP.core.XYZR(pm), IMP.core.XYZR(pd))
              < density_cutoff) for pd in density_ps]
    logterm = sum(np.log(scale * (m + eps) / (d + eps)) ** 2
                  for m, d in zip(dm, dd))
    const = (sum(np.log(d) for d in dd) + (3. + nd) / 2. * np.log(2.)
             + 0.5 * np.log(np.pi) - gammaln(nd / 2.))
    slope_score = slope * sum(
        min(IMP.core.get_distance(IMP.core.XYZ(pm), IMP.core.XYZ(pd))
            for pd in density_ps) for pm in model_ps)
    return nd * 0.5 * np.log(logterm) + const + slope_score


def shuffle_particles(ps):
    for p in ps:
        tr = IMP.algebra.get_random_local_transformation(
            IMP.algebra.Vector3D(0, 0, 0), 2.0, 1.0)
        IMP.core.transform(IMP.core.RigidBody(p), tr)


@IMP.test.skipIf(jax is None, "No JAX support")
class Tests(IMP.test.TestCase):
    def make_system(self, density_cutoff=1e8, slope=0., scale=1.0):
        m = IMP.Model()
        density_ps = create_random_gaussians(m, 4)
        model_ps = create_random_gaussians(m, 10)
        psigma = IMP.Particle(m)
        IMP.isd.Scale.setup_particle(psigma, scale)
        r = IMP.bayesianem.GaussianEMRestraint(
            m, model_ps, density_ps, psigma, 0., density_cutoff,
            slope, False, False)
        return m, model_ps, density_ps, psigma, r

    def get_jax_score_and_derivs(self, r, model_ps):
        ji = r._get_jax(space=IMP.jax.FreeSpace)
        jm = ji.get_jax_model()

        def score_xyz(xyz):
            jm2 = jm.copy()
            jm2['xyz'] = xyz
            return ji.score_func(jm2)
        score, grad = jax.jit(jax.value_and_grad(score_xyz))(jm['xyz'])
        pis = [p.get_index() for p in model_ps]
        return float(score), np.asarray(grad)[np.array(pis, dtype=int)]

    def get_cpp_score(self, r):
        # Make sure that the C++ global covariances are up to date
        sf = IMP.core.RestraintsScoringFunction([r])
        return sf.evaluate(False)

    def get_numerical_derivs(self, r, model_ps, step=1e-4):
        """Get derivatives of the C++ score (which doesn't calculate
           derivatives itself) by central finite differences"""
        derivs = []
        for p in model_ps:
            d = IMP.core.XYZ(p)
            orig = d.get_coordinates()
            pderiv = []
            for i in range(3):
                delta = IMP.algebra.Vector3D(0., 0., 0.)
                delta[i] = step
                d.set_coordinates(orig + delta)
                plus = self.get_cpp_score(r)
                d.set_coordinates(orig - delta)
                minus = self.get_cpp_score(r)
                pderiv.append((plus - minus) / (2. * step))
            d.set_coordinates(orig)
            derivs.append(pderiv)
        return np.array(derivs)

    def assert_matches_cpp(self, r, model_ps):
        cpp_score = self.get_cpp_score(r)
        cpp_derivs = self.get_numerical_derivs(r, model_ps)
        jax_score, jax_derivs = self.get_jax_score_and_derivs(r, model_ps)
        # JAX uses 32-bit floats by default, so use relative tolerances
        self.assertAlmostEqual(cpp_score, jax_score,
                               delta=1e-5 * abs(cpp_score))
        self.assertTrue(np.all(np.isfinite(jax_derivs)))
        scale = np.max(np.abs(cpp_derivs))
        self.assertLess(np.max(np.abs(cpp_derivs - jax_derivs)),
                        1e-3 * scale)

    def test_jax(self):
        """Test JAX implementation of bayesianem GaussianEMRestraint"""
        m, model_ps, density_ps, psigma, r = self.make_system()
        for i in range(3):
            # Moving the model also rotates the Gaussians; JAX should
            # calculate covariances from the new orientations
            shuffle_particles(model_ps)
            self.assert_matches_cpp(r, model_ps)

    def test_jax_slope(self):
        """Test JAX bayesianem GaussianEMRestraint with slope"""
        m, model_ps, density_ps, psigma, r = self.make_system(slope=0.1)
        self.assert_matches_cpp(r, model_ps)

    def test_jax_scale(self):
        """Test JAX bayesianem GaussianEMRestraint with non-unit sigma"""
        m, model_ps, density_ps, psigma, r = self.make_system(scale=2.5)
        self.assert_matches_cpp(r, model_ps)

    def test_jax_scale_derivative(self):
        """Test JAX bayesianem GaussianEMRestraint derivative wrt sigma"""
        m, model_ps, density_ps, psigma, r = self.make_system(scale=2.5)
        sigma = IMP.isd.Scale(psigma)
        ji = r._get_jax(space=IMP.jax.FreeSpace)
        jm = ji.get_jax_model()
        key = IMP.isd.Scale.get_scale_key().get_string()

        def score_scale(s):
            jm2 = jm.copy()
            jm2[key] = IMP.jax._CompactArray(s, jm[key].remap)
            return ji.score_func(jm2)
        grad = jax.grad(score_scale)(jm[key].data)
        jax_deriv = float(IMP.jax._CompactArray(grad, jm[key].remap)[
            psigma.get_index()])
        step = 1e-4
        sigma.set_scale(2.5 + step)
        plus = self.get_cpp_score(r)
        sigma.set_scale(2.5 - step)
        minus = self.get_cpp_score(r)
        sigma.set_scale(2.5)
        num_deriv = (plus - minus) / (2. * step)
        self.assertAlmostEqual(jax_deriv, num_deriv,
                               delta=1e-3 * abs(num_deriv))

    def test_jax_cutoff(self):
        """Test JAX bayesianem GaussianEMRestraint with cutoff"""
        m, model_ps, density_ps, psigma, r = self.make_system(
            density_cutoff=0., slope=0.1)
        exp_score = reference_score(model_ps, density_ps, 1.0, 0., 0.1)
        jax_score, jax_derivs = self.get_jax_score_and_derivs(r, model_ps)
        self.assertAlmostEqual(exp_score, jax_score,
                               delta=1e-5 * abs(exp_score))
        self.assertTrue(np.all(np.isfinite(jax_derivs)))

    def test_jax_no_overlap(self):
        """Test JAX bayesianem GaussianEMRestraint with no overlap"""
        m, model_ps, density_ps, psigma, r = self.make_system(
            density_cutoff=0., slope=0.1)
        # Move the model far away from the density, beyond the cutoff
        for p in model_ps:
            IMP.core.transform(IMP.core.RigidBody(p),
                               IMP.algebra.Transformation3D(
                                   IMP.algebra.Vector3D(1000., 0., 0.)))
        cpp_score = self.get_cpp_score(r)
        exp_score = reference_score(model_ps, density_ps, 1.0, 0., 0.1)
        self.assertAlmostEqual(cpp_score, exp_score,
                               delta=1e-6 * abs(exp_score))
        # Score should be finite, and derivatives come from the slope only
        self.assert_matches_cpp(r, model_ps)

    def test_jax_weight(self):
        """Test that JAX bayesianem GaussianEMRestraint respects weight"""
        m, model_ps, density_ps, psigma, r = self.make_system()
        r.set_weight(10.)
        self.assert_matches_cpp(r, model_ps)

    def test_jax_periodic(self):
        """Test JAX bayesianem GaussianEMRestraint rejects periodic space"""
        m, model_ps, density_ps, psigma, r = self.make_system()
        space = IMP.jax.PeriodicSpace([100., 100., 100.])
        self.assertRaises(NotImplementedError, r._get_jax, space=space)


if __name__ == '__main__':
    IMP.test.main()
