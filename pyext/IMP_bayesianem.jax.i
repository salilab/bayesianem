%extend IMP::bayesianem::GaussianEMRestraint {
  %pythoncode %{
    def _get_jax(self, space):
        """Get a JAX implementation of this restraint.

           Unlike the C++ implementation, which uses a close pair container
           (which may contain some pairs up to the cutoff plus twice the
           slack), every model-density pair is considered here, and only
           those whose sphere distance is less than the cutoff are scored.
           Model Gaussian covariances are calculated from the current
           orientation of each Gaussian, so the score can also be
           differentiated with respect to orientation, as well as with
           respect to the global sigma. Masses, variances, and density
           Gaussian positions and covariances are assumed to be fixed.

           Periodic boundary conditions are not supported, since EM
           density maps are not periodic."""
        import numpy as np
        import jax
        import jax.numpy as jnp
        import IMP.jax
        import IMP.core
        import IMP.atom
        import IMP.isd
        import IMP.core._jax_rigid
        from IMP.algebra.jax import _quaternion_to_rotation_matrix
        from IMP.isd._jax_util import get_gaussian_overlap

        if space is not IMP.jax.FreeSpace:
            raise NotImplementedError(
                "GaussianEMRestraint does not support periodic boundaries")

        m = self.get_model()

        def get_indexes(pis):
            return np.array([int(p) for p in pis], dtype=int)

        model_pis = self.get_model_particle_indexes()
        density_pis = self.get_density_particle_indexes()
        model_ps = get_indexes(model_pis)
        density_ps = get_indexes(density_pis)
        slope_ps = get_indexes(self.get_slope_particle_indexes())
        sigma_index = int(self.get_global_sigma_particle_index())
        model_mass = np.array([IMP.atom.Mass(m, p).get_mass()
                               for p in model_pis])
        density_mass = np.array([IMP.atom.Mass(m, p).get_mass()
                                 for p in density_pis])
        model_var = np.array([IMP.core.Gaussian(m, p).get_variances()
                              for p in model_pis])
        density_covar = np.array(
            [np.asarray(IMP.core.Gaussian(m, p).get_global_covariance())
             for p in density_pis])
        # Each Gaussian is also a RigidBody; get the index into the
        # array of rigid body quaternions for each model Gaussian
        rb_from_particle = {
            int(p): i for (i, p) in enumerate(
                IMP.core._jax_rigid._get_rigid_body_indexes(m))}
        model_rbs = np.array([rb_from_particle[p] for p in model_ps],
                             dtype=int)
        md_mass = model_mass[:, np.newaxis] * density_mass[np.newaxis, :]
        density_cutoff = self.get_density_cutoff_distance()
        slope = self.get_slope()
        # Overlap of each density particle with the entire density
        dd_scores = np.array(self.get_density_self_scores())
        const_score = self.get_constant_score_term()
        ndensity = len(density_ps)
        # Small offset used by the C++ implementation to avoid log(0)
        eps = 1e-10

        def get_model_covariances(jm):
            quat = jm['rigid_bodies'].quaternion[model_rbs]
            # Note that this "rotation matrix" is the transpose of that
            # used in C++ (it is used to transform row vectors), so the
            # global covariance R diag(var) R^T is M^T diag(var) M
            rot = jax.vmap(_quaternion_to_rotation_matrix)(quat)
            return jnp.einsum('nji,nj,njk->nik', rot, model_var, rot)

        def jax_score(jm):
            xyz = jm['xyz']
            radius = jm['r']
            scale = jm[IMP.isd.Scale.get_scale_key().get_string()][
                sigma_index]
            xm = xyz[model_ps]
            xd = xyz[density_ps]
            rm = radius[model_ps]
            rd = radius[density_ps]
            cm = get_model_covariances(jm)

            # Model-density overlap, summed for each density particle
            v_md = space.displacement(
                xd[jnp.newaxis, :] - xm[:, jnp.newaxis])
            ov_md = get_gaussian_overlap(
                v_md, cm[:, jnp.newaxis] + density_covar[jnp.newaxis, :],
                md_mass)
            md_mask = (space.distance(v_md) - rm[:, jnp.newaxis]
                       - rd[jnp.newaxis, :] < density_cutoff)
            dm_scores = jnp.sum(jnp.where(md_mask, ov_md, 0.), axis=0)

            lt = jnp.log(scale * (dm_scores + eps) / (dd_scores + eps))
            score = (0.5 * ndensity * jnp.log(jnp.sum(lt * lt))
                     + const_score)
            if slope > 0. and len(slope_ps) > 0:
                # Distance from each slope particle to the closest density
                # particle. Clamp the distance so that the gradient is not
                # NaN for coincident model and density particles
                dist = space.distance(
                    xyz[slope_ps][:, jnp.newaxis] - xd[jnp.newaxis, :],
                    min_dist=1e-8)
                score = score + slope * jnp.sum(jnp.min(dist, axis=1))
            return score

        return self._wrap_jax(
            jax_score, keys=['rigid_bodies', IMP.isd.Scale.get_scale_key()])
  %}
}
