/**
 * @file electromagnetic_ophelie_user_buoyancy.h
 * @brief Secondary-development slot: custom buoyancy ForcePrior for client NC.
 *
 * Default behavior matches linear Boussinesq:
 *   F = −mass · β · (T − T_ref) · g
 * Edit UpdateKernel::update below to install a client buoyancy model, then rebuild
 * test_3d_ophelie_french_natural_convection_frozen_q and select
 * --buoyancy-model=custom (or case material.buoyancy_model = "custom").
 *
 * Do not modify SPHinXsys src/; keep changes in this OPHELIE header only.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_USER_BUOYANCY_H
#define ELECTROMAGNETIC_OPHELIE_USER_BUOYANCY_H

#include "electromagnetic_ophelie_boussinesq.h"

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

/**
 * Drop-in ForcePrior companion to GravityForceCK.
 * Signature mirrors BoussinesqBuoyancyForceCK so the NC case can switch by name.
 */
class UserBuoyancyForceCK : public LocalDynamics, public ForcePriorCK
{
  public:
    UserBuoyancyForceCK(SPHBody &sph_body, const Gravity &gravity, Real beta, Real t_ref,
                        const std::string &temperature_field = "Temperature")
        : LocalDynamics(sph_body), ForcePriorCK(this->particles_, "UserBuoyancyForceCK"), gravity_(gravity),
          beta_(beta), t_ref_(t_ref),
          sv_force_tref_(std::make_unique<SingleVariable<Real>>("OphelieUserBuoyancyForceTref", t_ref)),
          sv_physical_time_(&sph_system_->svPhysicalTime()),
          dv_pos_(particles_->getVariableByName<Vecd>("Position")),
          dv_mass_(particles_->getVariableByName<Real>("Mass")),
          dv_temperature_(particles_->getVariableByName<Real>(temperature_field))
    {
    }

    void setForceReferenceTemperature(Real t_ref)
    {
        t_ref_ = t_ref;
        sv_force_tref_->setValue(t_ref);
    }
    Real getForceReferenceTemperature() const { return sv_force_tref_->getValue(); }

    class UpdateKernel : public ForcePriorCK::UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : ForcePriorCK::UpdateKernel(ex_policy, encloser), gravity_(encloser.gravity_), beta_(encloser.beta_),
              t_ref_(encloser.sv_force_tref_->DelegatedData(ex_policy)),
              physical_time_(encloser.sv_physical_time_->DelegatedData(ex_policy)),
              pos_(encloser.dv_pos_->DelegatedData(ex_policy)), mass_(encloser.dv_mass_->DelegatedData(ex_policy)),
              temperature_(encloser.dv_temperature_->DelegatedData(ex_policy))
        {
        }

        void update(size_t index_i, Real dt = 0.0)
        {
            (void)dt;
            // --- CLIENT SECONDARY DEVELOPMENT: replace the body of this function ---
            // Available: mass_[i], temperature_[i], *t_ref_, beta_, gravity_, pos_[i], *physical_time_
            const Vecd g_acc = gravity_.InducedAcceleration(pos_[index_i], *physical_time_);
            const Real t_ref = *t_ref_;
            this->current_force_[index_i] = -mass_[index_i] * beta_ * (temperature_[index_i] - t_ref) * g_acc;
            // --- end client edit region ---
            ForcePriorCK::UpdateKernel::update(index_i, dt);
        }

      protected:
        Gravity gravity_;
        Real beta_;
        Real *t_ref_;
        Real *physical_time_;
        Vecd *pos_;
        Real *mass_;
        Real *temperature_;
    };

  protected:
    Gravity gravity_;
    Real beta_;
    Real t_ref_;
    std::unique_ptr<SingleVariable<Real>> sv_force_tref_;
    SingleVariable<Real> *sv_physical_time_;
    DiscreteVariable<Vecd> *dv_pos_;
    DiscreteVariable<Real> *dv_mass_;
    DiscreteVariable<Real> *dv_temperature_;
};

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_USER_BUOYANCY_H
