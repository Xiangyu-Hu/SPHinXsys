/**
 * @file 	2d_droplet_impact_ck.cpp
 * @brief 	A liquid drop impact the solid boundary.
 * @author Shuaihao Zhang and Xiangyu Hu
 */
#include "near_wall_boundary_ck.hpp"
#include "sphinxsys.h"
#include "surface_tension_dynamics.hpp"
using namespace SPH;
//----------------------------------------------------------------------
//	Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real total_physical_time = 0.2; /**< TOTAL SIMULATION TIME*/
Real droplet_radius = 0.5;
Real DL = 10 * droplet_radius;                     /**< Tank length. */
Real DH = 3 * droplet_radius;                      /**< Tank height. */
Real particle_spacing_ref = droplet_radius / 20.0; /**< Initial reference particle spacing. */
Real BW = particle_spacing_ref * 4;                /**< Extending width for BCs. */
Vecd droplet_center(DL / 2.0, droplet_radius);
//----------------------------------------------------------------------
//	Material parameters.
//----------------------------------------------------------------------
Real rho0_f = 1.0;       /**< Reference density of water. */
Real rho0_a = 1.0e-3;    /**< Reference density of air. */
Real U_ref = 5.0;        /**< Characteristic velocity. */
Real c_f = 10.0 * U_ref; /**< Reference sound speed. */
Real mu_f = 5.0e-3;      /**< Water viscosity. */
Real mu_a = 5.0e-5;      /**< Air viscosity. */
Real surface_tension_coeff = 0.1;
Real Re_water = rho0_f * U_ref * 2 * droplet_radius / mu_f;
Real We_water = rho0_f * U_ref * U_ref * 2 * droplet_radius / surface_tension_coeff;
//----------------------------------------------------------------------
//	Initial velocity
//----------------------------------------------------------------------
class InitialCondition
    : public fluid_dynamics::FluidInitialCondition
{
  public:
    explicit InitialCondition(RealBody &real_body)
        : fluid_dynamics::FluidInitialCondition(real_body) {};

  protected:
    void update(size_t index_i, Real dt)
    {
        vel_[index_i][1] = -U_ref;
    };
};
//----------------------------------------------------------------------
//	Main program starts here.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    //----------------------------------------------------------------------
    //	Build up an SPHSystem.
    //----------------------------------------------------------------------
    BoundingBoxd system_domain_bounds(Vec2d(-BW, -BW), Vec2d(DL + BW, DH + BW));
    SPHSystem sph_system(system_domain_bounds, particle_spacing_ref);
    sph_system.setRunParticleRelaxation(false);
    sph_system.setReloadParticles(true);
    sph_system.handleCommandlineOptions(ac, av);
    //----------------------------------------------------------------------
    //	Geometric shapes.
    //----------------------------------------------------------------------
    GeometricShapeBox inner_wall_shape(BoundingBoxd(Vecd(0.0, 0.0), Vecd(DL, DH)), "InnerWall");
    GeometricShapeBox outer_wall_shape(BoundingBoxd(Vecd(-BW, -BW), Vecd(DL + BW, DH + BW)), "OuterWall");
    GeometricShapeBall droplet_shape(droplet_center, droplet_radius, "WaterBody");

    ComplexShape air_body_shape("AirBody");
    air_body_shape.add(&inner_wall_shape);
    air_body_shape.subtract(&droplet_shape);

    ComplexShape wall_boundary_shape("WallBoundary");
    wall_boundary_shape.add(&outer_wall_shape);
    wall_boundary_shape.subtract(&inner_wall_shape);
    //----------------------------------------------------------------------
    //	Run particle relaxation before the simulation.
    //----------------------------------------------------------------------
    if (sph_system.RunParticleRelaxation())
    {
        RelaxationSystem relaxation_system(system_domain_bounds, particle_spacing_ref);
        auto &water_body = relaxation_system.addBody<RealBody>(droplet_shape);
        auto &air_body = relaxation_system.addBody<RealBody>(air_body_shape);
        auto &wall_boundary = relaxation_system.addBody<SolidBody>(wall_boundary_shape);

        LevelSetShape &level_set_shape = water_body.defineBodyLevelSetShape(par_ck, 2.0).writeLevelSet();
        water_body.generateParticles<BaseParticles, Lattice>();
        air_body.generateParticles<BaseParticles, Lattice>();
        wall_boundary.generateParticles<BaseParticles, Lattice>();
        //----------------------------------------------------------------------
        //	Creating body parts.
        //----------------------------------------------------------------------
        NearShapeSurface near_body_surface(water_body);
        //----------------------------------------------------------------------
        //	Define body relation map used for particle relaxation.
        //----------------------------------------------------------------------
        auto &water_inner = relaxation_system.addInnerRelation(water_body);
        auto &air_inner = relaxation_system.addInnerRelation(air_body);
        auto &air_water_contact = relaxation_system.addContactRelation(air_body, water_body);
        auto &air_wall_contact = relaxation_system.addContactRelation(air_body, wall_boundary);

        //----------------------------------------------------------------------
        // Define SPH solver with particle methods and execution policies.
        //----------------------------------------------------------------------
        SPHSolver sph_solver(relaxation_system);
        auto &main_methods = sph_solver.getMainMethodContainer();
        auto &host_methods = sph_solver.getHostMethodContainer();
        //----------------------------------------------------------------------
        //	Define the methods for particle relaxation.
        //----------------------------------------------------------------------
        StdVec<RealBody *> real_bodies = {&water_body, &air_body};

        host_methods.addStateDynamics<RandomizeParticlePositionCK>(real_bodies).exec(); // host method able to run immediately

        ParticleDynamicsGroup update_cell_linked_list = main_methods.addCellLinkedListDynamics(real_bodies);
        auto &wall_update_cell_linked_list = main_methods.addCellLinkedListDynamics(wall_boundary);
        ParticleDynamicsGroup update_relation;
        update_relation.add(&main_methods.addRelationDynamics(water_inner));
        update_relation.add(&main_methods.addRelationDynamics(air_inner, air_water_contact, air_wall_contact));
        ParticleDynamicsGroup update_configuration = update_cell_linked_list + update_relation;

        ParticleDynamicsGroup relaxation_residual;
        relaxation_residual.add(&main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(water_inner)
                                     .addPostStateDynamics<LevelsetKernelGradientIntegral>(water_body, level_set_shape));
        relaxation_residual.add(&main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(air_inner)
                                     .addPostContactInteraction<Boundary, NoKernelCorrectionCK>(air_water_contact)
                                     .addPostContactInteraction<Boundary, NoKernelCorrectionCK>(air_wall_contact));

        ReduceDynamicsGroup relaxation_scaling = main_methods.addReduceDynamics<ReduceMin<Real>, RelaxationScalingCK>(real_bodies);

        ParticleDynamicsGroup update_particle_position = main_methods.addStateDynamics<PositionRelaxationCK>(real_bodies);
        update_particle_position.add(&main_methods.addStateDynamics<LevelsetBounding>(near_body_surface));
        //----------------------------------------------------------------------
        //	Define simple file input and outputs functions.
        //----------------------------------------------------------------------
        auto &body_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(relaxation_system);
        auto &write_particle_reload_files = main_methods.addIODynamics<ReloadParticleIOCK>(relaxation_system);
        //----------------------------------------------------------------------
        //	First output before the simulation.
        //----------------------------------------------------------------------
        body_state_recorder.writeToFile(0);
        //----------------------------------------------------------------------
        //	Prepare for the time integration loop.
        //----------------------------------------------------------------------
        wall_update_cell_linked_list.exec();
        //----------------------------------------------------------------------
        //	From here iteration for particle relaxation begins.
        //----------------------------------------------------------------------
        int ite = 0;
        int relax_step = 1000;
        while (ite < relax_step)
        {
            update_configuration.exec();
            relaxation_residual.exec();
            Real relaxation_step = relaxation_scaling.exec();
            update_particle_position.exec(relaxation_step);

            ite += 1;
            if (ite % 100 == 0)
            {
                std::cout << std::fixed << std::setprecision(9) << "Relaxation steps N = " << ite << "\n";
                body_state_recorder.writeToFile(ite);
            }
        }
        std::cout << "The physics relaxation process of ball particles finish !" << std::endl;
        write_particle_reload_files.writeToFile(0);
        return 0;
    }
    std::cout << "Reynolds number: " << Re_water << std::endl;
    std::cout << "Weber number: " << We_water << std::endl;
    //----------------------------------------------------------------------
    //	Creating bodies with corresponding materials.
    //----------------------------------------------------------------------
    FluidBody water_body(sph_system, droplet_shape);
    water_body.defineMatterMaterial<WeaklyCompressibleFluid>(rho0_f, c_f);
    water_body.addMaterialProperty<Viscosity>(mu_f);

    FluidBody air_body(sph_system, air_body_shape);
    air_body.defineBodyLevelSetShape();
    air_body.defineMatterMaterial<WeaklyCompressibleFluid>(rho0_a, c_f);
    air_body.addMaterialProperty<Viscosity>(mu_a);

    SolidBody wall_boundary(sph_system, wall_boundary_shape);
    wall_boundary.defineMatterMaterial<Solid>();
    water_body.generateParticles<BaseParticles, Reload>(water_body.Name());
    air_body.generateParticles<BaseParticles, Reload>(air_body.Name());
    wall_boundary.generateParticles<BaseParticles, Reload>(wall_boundary.Name());
    //----------------------------------------------------------------------
    //	Define body relation map.
    //	The contact map gives the topological connections between the bodies.
    //	Basically the the range of bodies to build neighbor particle lists.
    //----------------------------------------------------------------------
    auto &water_inner = sph_system.addInnerRelation(water_body);
    auto &water_air_contact = sph_system.addContactRelation(water_body, air_body);
    auto &water_wall_contact = sph_system.addContactRelation(water_body, wall_boundary);
    auto &air_inner = sph_system.addInnerRelation(air_body);
    auto &air_water_contact = sph_system.addContactRelation(air_body, water_body);
    auto &air_wall_contact = sph_system.addContactRelation(air_body, wall_boundary);
    //----------------------------------------------------------------------
    // Define SPH solver with particle methods and execution policies.
    //----------------------------------------------------------------------
    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.getMainMethodContainer();
    auto &host_methods = sph_solver.getHostMethodContainer();
    //----------------------------------------------------------------------
    // Define the numerical methods used in the simulation.
    // Note that there may be data dependence on the sequence of constructions.
    // Generally, the configuration dynamics, such as update cell linked list,
    // update body relations, are defiend first.
    // Then the geometric models or simple objects without data dependencies,
    // such as gravity, initialized normal direction.
    // After that, the major physical particle dynamics model should be introduced.
    // Finally, the auxiliary models such as time step estimator, initial condition,
    // boundary condition and other constraints should be defined.
    //----------------------------------------------------------------------
    host_methods.addStateDynamics<NormalFromSubShapeAndOpCK>(wall_boundary, "InnerWall").exec(); // host method able to run immediately
    host_methods.addStateDynamics<VariableAssignment, ConstantValue<Vecd>>(water_body, "Velocity", Vecd(0.0, -U_ref)).exec();

    StdVec<FluidBody *> fluid_bodies = {&water_body, &air_body};

    ParticleDynamicsGroup update_fluid_cell_linked_list = main_methods.addCellLinkedListDynamics(fluid_bodies);
    auto &wall_cell_linked_list = main_methods.addCellLinkedListDynamics(wall_boundary);
    ParticleDynamicsGroup update_fluid_relation;
    update_fluid_relation.add(&main_methods.addRelationDynamics(water_inner, water_air_contact, water_wall_contact));
    update_fluid_relation.add(&main_methods.addRelationDynamics(air_inner, air_water_contact, air_wall_contact));
    ParticleDynamicsGroup update_fluid_configuration = update_fluid_cell_linked_list + update_fluid_relation;
    ParticleDynamicsGroup fluid_particle_sorting = main_methods.addSortDynamics(fluid_bodies);

    ParticleDynamicsGroup advection_step_setup = main_methods.addStateDynamics<fluid_dynamics::AdvectionStepSetup>(fluid_bodies);
    ParticleDynamicsGroup update_particle_position = main_methods.addStateDynamics<fluid_dynamics::UpdateParticlePosition>(fluid_bodies);

    ParticleDynamicsGroup fluid_linear_correction_matrix;
    fluid_linear_correction_matrix.add(
        &main_methods.addInteractionDynamicsWithUpdate<LinearCorrectionMatrix>(water_inner)
             .addPostContactInteraction(water_air_contact)
             .addPostContactInteraction(water_wall_contact));
    fluid_linear_correction_matrix.add(
        &main_methods.addInteractionDynamicsWithUpdate<LinearCorrectionMatrix>(air_inner)
             .addPostContactInteraction(air_water_contact)
             .addPostContactInteraction(air_wall_contact));

    ParticleDynamicsGroup acoustic_step_1st_half;
    acoustic_step_1st_half.add(
        &main_methods.addInteractionDynamicsOneLevel<
                         fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK, LinearCorrectionCK>(water_inner)
             .addPostContactInteraction<AcousticRiemannSolverCK, LinearCorrectionCK>(water_air_contact)
             .addPostContactInteraction<Wall, AcousticRiemannSolverCK, LinearCorrectionCK>(water_wall_contact));
    acoustic_step_1st_half.add(
        &main_methods.addInteractionDynamicsOneLevel<
                         fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK, LinearCorrectionCK>(air_inner)
             .addPostContactInteraction<AcousticRiemannSolverCK, LinearCorrectionCK>(air_water_contact)
             .addPostContactInteraction<Wall, AcousticRiemannSolverCK, LinearCorrectionCK>(air_wall_contact));

    ParticleDynamicsGroup acoustic_step_2nd_half;
    acoustic_step_2nd_half.add(
        &main_methods.addInteractionDynamicsOneLevel<
                         fluid_dynamics::AcousticStep2ndHalf, AcousticRiemannSolverCK, LinearCorrectionCK>(water_inner)
             .addPostContactInteraction<AcousticRiemannSolverCK, LinearCorrectionCK>(water_air_contact)
             .addPostContactInteraction<Wall, AcousticRiemannSolverCK, LinearCorrectionCK>(water_wall_contact));
    acoustic_step_2nd_half.add(
        &main_methods.addInteractionDynamicsOneLevel<
                         fluid_dynamics::AcousticStep2ndHalf, AcousticRiemannSolverCK, LinearCorrectionCK>(air_inner)
             .addPostContactInteraction<AcousticRiemannSolverCK, LinearCorrectionCK>(air_water_contact)
             .addPostContactInteraction<Wall, AcousticRiemannSolverCK, LinearCorrectionCK>(air_wall_contact));

    ParticleDynamicsGroup density_regularization;
    density_regularization.add(
        &main_methods.addInteractionDynamics<fluid_dynamics::CompressionSummation>(water_inner)
             .addPostContactInteraction(water_air_contact)
             .addPostContactInteraction(water_wall_contact)
             .addPostStateDynamics<fluid_dynamics::DensityRegularization, WeaklyCompressibleFluid, Internal>(water_body));
    density_regularization.add(
        &main_methods.addInteractionDynamics<fluid_dynamics::CompressionSummation>(air_inner)
             .addPostContactInteraction(air_water_contact)
             .addPostContactInteraction(air_wall_contact)
             .addPostStateDynamics<fluid_dynamics::DensityRegularization, WeaklyCompressibleFluid, Internal>(air_body));

    ParticleDynamicsGroup transport_correction;
    transport_correction.add(
        &main_methods.addInteractionDynamics<KernelGradientIntegral, LinearCorrectionCK>(air_inner)
             .addPostContactInteraction<Boundary, LinearCorrectionCK>(air_water_contact)
             .addPostContactInteraction<Boundary, LinearCorrectionCK>(air_wall_contact)
             .addPostStateDynamics<fluid_dynamics::TransportVelocityCorrectionCK, TruncatedLinear>(air_body));
    transport_correction.add(
        &main_methods.addInteractionDynamics<KernelGradientIntegral, LinearCorrectionCK>(water_inner)
             .addPostContactInteraction<Boundary, LinearCorrectionCK>(water_air_contact)
             .addPostContactInteraction<Boundary, LinearCorrectionCK>(water_wall_contact)
             .addPostStateDynamics<fluid_dynamics::TransportVelocityCorrectionCK, TruncatedLinear>(water_body));

    ParticleDynamicsGroup viscous_force;
    viscous_force.add(
        &main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::ViscousForceCK, Viscosity, LinearCorrectionCK>(air_inner)
             .addPostContactInteraction<Viscosity, LinearCorrectionCK>(air_water_contact)
             .addPostContactInteraction<Wall, Viscosity, LinearCorrectionCK>(air_wall_contact));
    viscous_force.add(
        &main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::ViscousForceCK, Viscosity, LinearCorrectionCK>(water_inner)
             .addPostContactInteraction<Viscosity, LinearCorrectionCK>(water_air_contact)
             .addPostContactInteraction<Wall, Viscosity, LinearCorrectionCK>(water_wall_contact));

    ParticleDynamicsGroup surface_tension;
    surface_tension.add(&main_methods.addInteractionDynamics<fluid_dynamics::SurfaceStressCK, LinearCorrectionCK>(water_air_contact, surface_tension_coeff));
    surface_tension.add(&main_methods.addInteractionDynamics<fluid_dynamics::SurfaceStressCK, LinearCorrectionCK>(air_water_contact, surface_tension_coeff));
    surface_tension.add(
        &main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::SurfaceStressForceCK, LinearCorrectionCK>(air_inner, surface_tension_coeff)
             .addPostContactInteraction<LinearCorrectionCK>(air_water_contact, surface_tension_coeff));
    surface_tension.add(
        &main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::SurfaceStressForceCK, LinearCorrectionCK>(water_inner, surface_tension_coeff)
             .addPostContactInteraction<LinearCorrectionCK>(water_air_contact, surface_tension_coeff));

    ParticleDynamicsGroup near_wall_bounding;
    near_wall_bounding.add(&main_methods.addInteractionDynamicsOneLevel<fluid_dynamics::BoundingFromWallCK>(air_wall_contact));
    near_wall_bounding.add(&main_methods.addInteractionDynamicsOneLevel<fluid_dynamics::BoundingFromWallCK>(water_wall_contact));

    ReduceDynamicsGroup advection_time_step = main_methods.addReduceDynamics<ReduceMin<Real>, fluid_dynamics::AdvectionViscousTimeStepCK>(fluid_bodies, U_ref, 0.1);
    ReduceDynamicsGroup acoustic_time_step = main_methods.addReduceDynamics<ReduceMin<Real>, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>>(fluid_bodies, 0.6);
    acoustic_time_step.add(&host_methods.addReturnDynamics<fluid_dynamics::SurfaceTensionTimeStepCK>(water_air_contact, surface_tension_coeff));
    //----------------------------------------------------------------------
    //	Define the methods for I/O operations, observations
    //	and regression tests of the simulation.
    //----------------------------------------------------------------------
    auto &body_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(sph_system);
    body_state_recorder.addToWrite<Vecd>(water_body, "ColorGradient");
    body_state_recorder.addToWrite<Vecd>(air_body, "ColorGradient");
    auto &record_water_mechanical_energy =
        main_methods.addReduceRegression<RegressionTestDynamicTimeWarping, TotalKineticEnergyCK>(water_body);
    //----------------------------------------------------------------------
    //	Define time stepper with end and start time.
    //----------------------------------------------------------------------
    TimeStepper &time_stepper = sph_solver.getTimeStepper();
    //----------------------------------------------------------------------
    //	Setup for advection-step based time-stepping control
    //----------------------------------------------------------------------
    auto &advection_step = time_stepper.addTriggerByInterval(advection_time_step.exec());
    size_t advection_steps = sph_system.RestartStep();
    int screening_interval = 100;
    int observation_interval = screening_interval * 2;
    auto &state_recording = time_stepper.addTriggerByInterval(total_physical_time / 50.0);
    //----------------------------------------------------------------------
    //	Prepare for the time integration loop.
    //----------------------------------------------------------------------
    wall_cell_linked_list.exec();
    update_fluid_configuration.exec();

    density_regularization.exec();
    fluid_linear_correction_matrix.exec();
    advection_step_setup.exec();
    //----------------------------------------------------------------------
    //	First output before the integration loop.
    //----------------------------------------------------------------------
    body_state_recorder.writeToFile();
    record_water_mechanical_energy.writeToFile(advection_steps);
    //----------------------------------------------------------------------
    //	Main loop starts here.
    //----------------------------------------------------------------------
    //----------------------------------------------------------------------
    //	Statistics for the computing time information
    //----------------------------------------------------------------------
    TimeInterval interval_output;
    TimeInterval interval_advection_step;
    TimeInterval interval_acoustic_step;
    TimeInterval interval_updating_configuration;
    TickCount t0 = TickCount::now();
    //----------------------------------------------------------------------
    //	Single time stepping loop is used for multi-time stepping.
    //----------------------------------------------------------------------
    while (!time_stepper.isEndTime(total_physical_time))
    {
        //----------------------------------------------------------------------
        //	the fastest and most frequent acostic time stepping.
        //----------------------------------------------------------------------
        TickCount time_instance = TickCount::now();
        Real acoustic_dt = time_stepper.incrementPhysicalTime(acoustic_time_step);
        acoustic_step_1st_half.exec(acoustic_dt);
        acoustic_step_2nd_half.exec(acoustic_dt);
        interval_acoustic_step += TickCount::now() - time_instance;
        //----------------------------------------------------------------------
        //	the following are slower and less frequent time stepping.
        //----------------------------------------------------------------------
        if (advection_step(advection_time_step))
        {
            advection_steps++;
            update_particle_position.exec();
            near_wall_bounding.exec();

            /** Output body state during the simulation according output_interval. */
            time_instance = TickCount::now();
            /** screen output, write body observables and restart files  */
            if (advection_steps % screening_interval == 0)
            {
                std::cout << std::fixed << std::setprecision(9) << "N=" << advection_steps
                          << "	Time = " << time_stepper.getPhysicalTime() << "	"
                          << "	advection_dt = " << advection_step.getInterval()
                          << "	acoustic_dt = " << time_stepper.getGlobalTimeStepSize() << "\n";
            }

            if (advection_steps % observation_interval == 0)
            {
                record_water_mechanical_energy.writeToFile(advection_steps);
            }

            if (state_recording())
            {
                body_state_recorder.writeToFile();
            }
            interval_output += TickCount::now() - time_instance;

            /** Particle sort, update cell linked list and configuration. */
            time_instance = TickCount::now();
            if (advection_steps % 100)
            {
                fluid_particle_sorting.exec();
            }
            update_fluid_configuration.exec();
            interval_updating_configuration += TickCount::now() - time_instance;

            /** outer loop for dual-time criteria time-stepping. */
            time_instance = TickCount::now();
            density_regularization.exec();
            advection_step_setup.exec();
            transport_correction.exec();
            surface_tension.exec();
            viscous_force.exec();
            fluid_linear_correction_matrix.exec();
            interval_advection_step += TickCount::now() - time_instance;
        }
    }
    //----------------------------------------------------------------------
    // Summary for wall time used for the simulation.
    //----------------------------------------------------------------------
    TimeInterval tt = TickCount::now() - t0 - interval_output;
    std::cout << "Total wall time for computation: " << tt.seconds()
              << " seconds." << std::endl;
    std::cout << std::fixed << std::setprecision(9) << "interval_advection_step ="
              << interval_advection_step.seconds() << "\n";
    std::cout << std::fixed << std::setprecision(9) << "interval_acoustic_step = "
              << interval_acoustic_step.seconds() << "\n";
    std::cout << std::fixed << std::setprecision(9) << "interval_updating_configuration = "
              << interval_updating_configuration.seconds() << "\n";
    //----------------------------------------------------------------------
    // Post-run regression test to ensure that the case is validated
    //----------------------------------------------------------------------
    if (sph_system.GenerateRegressionData())
    {
        record_water_mechanical_energy.generateDataBase(1.0e-3);
    }
    else if (sph_system.RestartStep() == 0)
    {
        record_water_mechanical_energy.testResult();
    }

    return 0;
}