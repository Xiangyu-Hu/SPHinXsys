/**
 * @file 	force_on_structure_reaction.cpp
 * @brief 	Check that the pressure and viscous forces on a structure are the
 *          exact reaction of the wall forces on the fluid.
 * @details A fluid block slides with uniform velocity over a structure at rest.
 *          All forces are evaluated once on a fixed configuration.
 */
#include "sphinxsys.h"
#include <gtest/gtest.h>
using namespace SPH;

const Real L = 1.0, H = 0.5, T = 0.2;
const Real rho0 = 1.0, c0 = 10.0, mu = 0.1, U0 = 1.0, compression0 = 1.01;

class FluidShape : public ComplexShape
{
  public:
    explicit FluidShape(const std::string &name) : ComplexShape(name)
    {
        add<GeometricShapeBox>(Transform(Vecd(0.5 * L, 0.5 * H)), Vecd(0.5 * L, 0.5 * H));
    }
};
class SolidShape : public ComplexShape
{
  public:
    explicit SolidShape(const std::string &name) : ComplexShape(name)
    {
        add<GeometricShapeBox>(Transform(Vecd(0.5 * L, -0.5 * T)), Vecd(0.5 * L, 0.5 * T));
    }
};

Vecd total(SPHBody &body, const std::string &name)
{
    BaseParticles &p = body.getBaseParticles();
    Vecd *v = p.getVariableDataByName<Vecd>(name);
    Vecd s = Vecd::Zero();
    for (size_t i = 0; i != p.TotalRealParticles(); ++i)
        s += v[i];
    return s;
}
void fillZero(SPHBody &body, const std::string &name)
{
    BaseParticles &p = body.getBaseParticles();
    Vecd *v = p.getVariableDataByName<Vecd>(name);
    for (size_t i = 0; i != p.TotalRealParticles(); ++i)
        v[i] = Vecd::Zero();
}
void expectReaction(const Vecd &force_on_fluid, const Vecd &force_on_structure)
{
    Real magnitude = force_on_fluid.norm();
    ASSERT_GT(magnitude, Real(0));
    std::cout << "ratio structure/fluid = " << std::fixed << std::setprecision(12)
              << force_on_structure.norm() / magnitude << std::endl;
    EXPECT_NEAR(force_on_structure.norm() / magnitude, 1.0, 1.0e-10);
    EXPECT_LE((force_on_structure + force_on_fluid).norm() / magnitude, 1.0e-10);
}

void checkReaction(Real dp)
{
    BoundingBoxd bounds(Vecd(-4.0 * dp, -T - 4.0 * dp), Vecd(L + 4.0 * dp, H + 4.0 * dp));
    SPHSystem sph_system(bounds, dp);
    FluidBody fluid(sph_system, makeShared<FluidShape>("Fluid"));
    fluid.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, c0);
    fluid.addMaterialProperty<Viscosity>(mu);
    fluid.generateParticles<BaseParticles, Lattice>();
    SolidBody solid(sph_system, makeShared<SolidShape>("Solid"));
    solid.defineAdaptationRatios(1.3, 1.0); // same smoothing length as the fluid
    solid.defineMatterMaterial<Solid>();
    solid.generateParticles<BaseParticles, Lattice>();
    solid.getBaseParticles().registerStateVariable<Vecd>("Velocity");

    Inner<> fluid_inner(fluid);
    Contact<> fluid_contact(fluid, solid);
    Contact<> solid_contact(solid, fluid);

    SPHSolver sph_solver(sph_system);
    auto &methods = sph_solver.getMainMethodContainer();
    methods.addStateDynamics<NormalFromBodyShapeCK>(solid).exec();
    methods.addStateDynamics<fluid_dynamics::AdvectionStepSetup>(fluid).exec();
    auto &update_fluid_cells = methods.addCellLinkedListDynamics(fluid);
    auto &update_solid_cells = methods.addCellLinkedListDynamics(solid);
    auto &update_fluid_relation = methods.addRelationDynamics(fluid_inner, fluid_contact);
    auto &update_solid_relation = methods.addRelationDynamics(solid_contact);

    auto &pressure_inner = methods.addInteractionDynamicsOneLevel<
        fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_inner);
    auto &pressure_with_wall =
        methods.addInteractionDynamicsOneLevel<
                   fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_inner)
            .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_contact);
    auto &dissipation_inner = methods.addInteractionDynamicsOneLevel<
        fluid_dynamics::AcousticStep2ndHalf, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_inner);
    auto &dissipation_with_wall =
        methods.addInteractionDynamicsOneLevel<
                   fluid_dynamics::AcousticStep2ndHalf, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_inner)
            .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(fluid_contact);
    auto &viscous_inner = methods.addInteractionDynamicsWithUpdate<
        fluid_dynamics::ViscousForceCK, Viscosity, NoKernelCorrectionCK>(fluid_inner);
    auto &viscous_with_wall =
        methods.addInteractionDynamicsWithUpdate<
                   fluid_dynamics::ViscousForceCK, Viscosity, NoKernelCorrectionCK>(fluid_inner)
            .addPostContactInteraction<Wall, Viscosity, NoKernelCorrectionCK>(fluid_contact);
    auto &viscous_on_solid = methods.addInteractionDynamics<FSI::ViscousForceOnStructure<
        fluid_dynamics::ViscousForceCK<Contact<Wall, Viscosity, NoKernelCorrectionCK>>>>(solid_contact);
    auto &pressure_on_solid = methods.addInteractionDynamics<FSI::PressureForceOnStructure<
        fluid_dynamics::AcousticStep2ndHalf<Contact<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>>>>(solid_contact);

    BaseParticles &fluid_particles = fluid.getBaseParticles();
    Vecd *vel = fluid_particles.getVariableDataByName<Vecd>("Velocity");
    Real *compression = fluid_particles.getVariableDataByName<Real>("Compression");
    for (size_t i = 0; i != fluid_particles.TotalRealParticles(); ++i)
    {
        vel[i] = Vecd(U0, 0.0);
        compression[i] = compression0;
    }
    update_fluid_cells.exec();
    update_solid_cells.exec();
    update_fluid_relation.exec();
    update_solid_relation.exec();

    // The wall part is obtained by removing the inner part.
    // The force on structure contains the pressure (1st half step) and dissipation (2nd half step).
    auto fluid_force = [&](auto &dynamics)
    {
        fillZero(fluid, "Force");
        dynamics.exec(0.0);
        return total(fluid, "Force");
    };
    Vecd pressure_on_fluid = fluid_force(pressure_with_wall) - fluid_force(pressure_inner) +
                             fluid_force(dissipation_with_wall) - fluid_force(dissipation_inner);
    pressure_on_solid.exec();
    {
        SCOPED_TRACE("pressure force");
        expectReaction(pressure_on_fluid, total(solid, "PressureForceFromFluid"));
    }

    viscous_inner.exec();
    Vecd viscous_inner_sum = total(fluid, "ViscousForce");
    viscous_with_wall.exec();
    Vecd viscous_on_fluid = total(fluid, "ViscousForce") - viscous_inner_sum;
    viscous_on_solid.exec();
    {
        SCOPED_TRACE("viscous force");
        expectReaction(viscous_on_fluid, total(solid, "ViscousForceFromFluid"));
    }
}

TEST(ForceOnStructure, ReactionCoarse)
{
    checkReaction(0.025);
}

TEST(ForceOnStructure, ReactionFine)
{
    checkReaction(0.0125);
}

int main(int ac, char *av[])
{
    testing::InitGoogleTest(&ac, av);
    return RUN_ALL_TESTS();
}
