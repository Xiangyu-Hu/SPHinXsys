/**
 * @file electromagnetic_ophelie_user_solid.h
 * @brief Secondary-development slot: paddle constitutive law for elastic client stirring.
 *
 * Default: identical to NeoHookeanSolid (product advanced elastic path).
 * To install a client law: override StressPK2 / StressCauchy / VolumetricKirchhoff below,
 * rebuild test_3d_ophelie_client_stirring_f0_elastic_fsi and/or
 * test_3d_ophelie_client_stirring_f1_heated_elastic, and select
 * --paddle-constitutive=custom (case stirring.paddle_constitutive = "custom").
 *
 * Keep edits in this file only; do not patch src/shared/materials.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_USER_SOLID_H
#define ELECTROMAGNETIC_OPHELIE_USER_SOLID_H

#include "elastic_solid.h"

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

class OphelieUserPaddleSolid : public NeoHookeanSolid
{
  public:
    explicit OphelieUserPaddleSolid(Real rho0, Real youngs_modulus, Real poisson_ratio)
        : NeoHookeanSolid(rho0, youngs_modulus, poisson_ratio)
    {
        material_type_name_ = "OphelieUserPaddleSolid";
    }
    virtual ~OphelieUserPaddleSolid() {};

    /** Second Piola–Kirchhoff stress from deformation gradient (client override point). */
    virtual Matd StressPK2(Matd &deformation, size_t particle_index_i) override
    {
        // --- CLIENT SECONDARY DEVELOPMENT: replace return body ---
        return NeoHookeanSolid::StressPK2(deformation, particle_index_i);
        // --- end client edit region ---
    }

    virtual Matd StressCauchy(Matd &almansi_strain, size_t particle_index_i) override
    {
        return NeoHookeanSolid::StressCauchy(almansi_strain, particle_index_i);
    }

    virtual Real VolumetricKirchhoff(Real J) override
    {
        return NeoHookeanSolid::VolumetricKirchhoff(J);
    }

    virtual std::string getRelevantStressMeasureName() override { return "Cauchy"; };

    class ConstituteKernel : public NeoHookeanSolid::ConstituteKernel
    {
      public:
        template <typename ExecutionPolicy>
        ConstituteKernel(const ExecutionPolicy &ex_policy, OphelieUserPaddleSolid &encloser)
            : NeoHookeanSolid::ConstituteKernel(ex_policy, encloser)
        {
        }
    };
};

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_USER_SOLID_H
