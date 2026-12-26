/**
 * @file 	mixed_poiseuille_flow.cpp
 * @brief 	3D mixed Poiseuille flow example.
 * @details This is a basic test case for mixed pressure/velocity inlet and outlet boundary conditions.
 * @author 	YuVirtonomy, Xiangyu Hu
 */

#include "sphinxsys.h" // SPHinXsys Library.
using namespace SPH;

//----------------------------------------------------------------------
//  Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real DL = 0.0075;                   /**< Channel length. */
Real DH = 0.001;                    /**< Channel height. */
Real global_resolution = DH / 16.0; /**< Reference particle spacing. */
Real error_tolerance = 5 * 0.01;    // Less than 3 percent when resolution is DH/20 and DL/DH = 20

Real BW = global_resolution * 4; /**< Extending width for BCs. */
StdVec<Vec3d> observer_location;
BoundingBoxd system_domain_bounds(
    Vec3d(-2.0 * BW, -2.0 * BW, -2.0 * BW),
    Vec3d(DL + 2.0 * BW, DH + 2.0 * BW, DH + 2.0 * BW));
//----------------------------------------------------------------------
//  Material parameters.
//----------------------------------------------------------------------
const Real Inlet_pressure = 0.1;
const Real Outlet_pressure = 0.0;
Real rho0_f = 1000.0;
Real Re = 50;
Real mu_f = std::sqrt(rho0_f * std::pow(DH, 3.0) * std::abs(Inlet_pressure - Outlet_pressure) / (32.0 * Re * DL));

/**
 * Analytical solution for a maximum velocity of laminar Poiseuille flow in a 3D pipe:
 *
 *    U_f = Δp * DH^2 / (16 * μ * L)
 *
 *  where:
 *    Δp = |p_in - p_out|
 *    DH  = channel diameter
 *    μ   = dynamic viscosity
 *    L   = channel length
 */
Real U_f = (DH * DH * std::abs(Inlet_pressure - Outlet_pressure)) /
           (16.0 * mu_f * DL);

// Compute speed of sound (c0) based on the pressure difference between inlet and outlet boundaries.
// Ensures density variations are limited to ~1% (WCSPH criterion), multiplied by 4 as a safety factor.
Real c_f = std::max(10.0 * U_f, sqrt(2 * (Inlet_pressure - Outlet_pressure) / (rho0_f * 0.01))); //

//----------------------------------------------------------------------
//  Geometric shapes for the channel and boundaries.
//----------------------------------------------------------------------
Real bidirectional_buffer_length = 3.0 * global_resolution;
Vec3d bidirectional_buffer_halfsize(
    0.5 * bidirectional_buffer_length, 0.5 * DH, 0.5 * DH);
Vec3d left_bidirectional_translation = bidirectional_buffer_halfsize;

Vec3d right_bidirectional_translation(
    DL - 0.5 * bidirectional_buffer_length, 0.5 * DH, 0.5 * DH);
Vec3d normal(1.0, 0.0, 0.0);

Vec3d translation_fluid(0.5 * DL, 0.5 * DH, 0.5 * DH);
//----------------------------------------------------------------------
//  Inlet velocity profile for the left boundary (Poiseuille-like).
//----------------------------------------------------------------------
class InflowVelocityPrescribed : public VelocityPrescribed<WeaklyCompressibleFluid>
{
    using BaseCondition = VelocityPrescribed<WeaklyCompressibleFluid>;

  public:
    InflowVelocityPrescribed(BaseParticles *particles, Real DH, Real U_f, Real mu_f)
        : BaseCondition(particles), DH_(DH), U_f_(U_f), tau_(0.1) {};

    class ComputingKernel : public BaseCondition::ComputingKernel
    {
      public:
        template <class ExecutionPolicy>
        ComputingKernel(const ExecutionPolicy &ex_policy, InflowVelocityPrescribed &encloser)
            : BaseCondition::ComputingKernel(ex_policy, encloser),
              DH_(encloser.DH_), U_f_(encloser.U_f_), tau_(encloser.tau_){};

        Real getAxisVelocity(const Vecd &input_position, const Real &input_axis_velocity, Real time)
        {
            Real y_centered = input_position[1];
            Real z_centered = input_position[2];
            Real r = std::sqrt(y_centered * y_centered + z_centered * z_centered);
            Real u_steady = U_f_ * (Real(1) - math::pow((Real(2) * r / DH_), Real(2)));
            Real transient_factor = Real(1) - math::exp(-time / tau_);
            return u_steady * transient_factor;
        };

      protected:
        Real DH_, U_f_, tau_;
    };

  protected:
    Real DH_, U_f_, tau_;
};
//----------------------------------------------------------------------
//  Helper function for the analytical solution.
//----------------------------------------------------------------------
Real poiseuille_3d_u_steady(Real y, Real z)
{
    // Shift y so that y_centered = 0 at the channel center.
    Real y_centered = y - 0.5 * DH;
    Real z_centered = z - 0.5 * DH;
    Real r = std::sqrt(y_centered * y_centered + z_centered * z_centered);

    return U_f * (1.0 - std::pow((2.0 * r / DH), 2));
}
//----------------------------------------------------------------------
//  Outlet pressure condition classes for right side.
//----------------------------------------------------------------------
class InletInflowPressureConditionRight : public BaseStateCondition
{
  public:
    InletInflowPressureConditionRight(BaseParticles *particles)
        : BaseStateCondition(particles) {};

    class ComputingKernel : public BaseStateCondition::ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseStateCondition::ComputingKernel(ex_policy, encloser) {}

        Real operator()(size_t /*index_i*/, Real /*time*/)
        {
            return Outlet_pressure;
        }
    };
};

//----------------------------------------------------------------------
//  Validate velocity from observer with analytical solution
//----------------------------------------------------------------------
int velocity_validation(
    const std::vector<Vec3d> &observer_location,
    const std::vector<Vec3d> &observer_vel,
    Real (*analytical_solution)(Real, Real),
    Real tolerance_factor,
    Real U_f)
{
    size_t total_passed = 0;
    size_t total_failed = 0;
    std::vector<std::string> messages;

    // Loop over each observer point and compare the x-component of the velocity.
    for (size_t index = 0; index < observer_location.size(); ++index)
    {
        Real y = observer_location[index][1];
        Real z = observer_location[index][2];
        Real vel_x_analytical = analytical_solution(y, z);
        Real vel_x_simulation = observer_vel[index][0];

        Real error = std::abs((vel_x_simulation - vel_x_analytical) / U_f);
        std::ostringstream msg;
        msg << "Measure at observer index " << index
            << " | Analytical: " << vel_x_analytical
            << " | Simulation: " << vel_x_simulation
            << " | Error: " << error;
        messages.push_back(msg.str());

        if (error <= tolerance_factor)
        {
            total_passed++;
        }
        else
        {
            total_failed++;
        }
    }

    // Print summary
    std::cout << "Detailed error measures:\n";
    for (const auto &msg : messages)
    {
        std::cout << msg << "\n";
    }
    std::cout << "[TEST SUMMARY] Velocity Validation:\n"
              << "Total Observations: " << observer_location.size() << "\n"
              << "Passed: " << total_passed << "\n"
              << "Failed: " << total_failed << "\n";

    // Final assertion for unit testing
    if (total_failed != 0)
    {
        std::cout << "Test failed with " << total_failed << " mismatches. Check log for details.";
        return 1;
    }
    return 0;
}

//----------------------------------------------------------------------
//	Main program starts here.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    //----------------------------------------------------------------------
    //	Build up an SPHSystem and IO environment.
    //----------------------------------------------------------------------
    SPHSystem sph_system(system_domain_bounds, global_resolution);
    sph_system.setRunParticleRelaxation(false);
    sph_system.handleCommandlineOptions(ac, av);
    //----------------------------------------------------------------------
    //	Setup geometry first.
    //----------------------------------------------------------------------
    size_t SimTK_resolution = 15;
    auto water_body_shape = makeShared<ComplexShape>("WaterBody");
    water_body_shape->add<TriangleMeshShapeCylinder>(Vec3d(1., 0., 0.), DH * 0.5,
                                                     DL * 0.5, SimTK_resolution,
                                                     translation_fluid);

    auto wall_body_shape = makeShared<ComplexShape>("WallBody");
    wall_body_shape->add<TriangleMeshShapeCylinder>(Vec3d(1., 0., 0.), DH * 0.5 + BW,
                                                    DL * 0.5, SimTK_resolution,
                                                    translation_fluid, "OuterBoundary");
    wall_body_shape->subtract<TriangleMeshShapeCylinder>(Vec3d(1., 0., 0.), DH * 0.5,
                                                         DL * 0.5 + BW, SimTK_resolution,
                                                         translation_fluid, "InnerBoundary");
    //----------------------------------------------------------------------
    //	Run particle relaxation for body-fitted distribution if chosen.
    //----------------------------------------------------------------------
    if (sph_system.RunParticleRelaxation())
    {
        RelaxationSystem relaxation_system(system_domain_bounds, global_resolution);

        SolidBody wall(relaxation_system, wall_body_shape);
        wall.generateParticles<BaseParticles, Lattice>();
        LevelSetShape &outer_level_set_shape = wall.defineComponentLevelSetShape("OuterBoundary", 2.0)
                                                   .writeLevelSet();
        NearShapeSurface near_wall_outer_surface(wall, "OuterBoundary");

        FluidBody water_body(relaxation_system, water_body_shape);
        LevelSetShape &water_level_set_shape = water_body.defineBodyLevelSetShape(2.0)
                                                   .writeLevelSet();
        water_body.generateParticles<BaseParticles, Lattice>();
        NearShapeSurface near_water_surface(water_body);

        Inner<> wall_inner(wall);
        Inner<> water_inner(water_body);
        Contact<> wall_contact(wall, water_body);
        //----------------------------------------------------------------------
        //	Methods used for particle relaxation.
        //----------------------------------------------------------------------
        SPHSolver sph_solver(relaxation_system);
        auto &main_methods = sph_solver.getHostMethodContainer();
        auto &host_methods = sph_solver.getHostMethodContainer();

        auto &wall_cell_linked_list = main_methods.addCellLinkedListDynamics(wall);
        auto &water_body_cell_linked_list = main_methods.addCellLinkedListDynamics(water_body);
        auto &water_update_inner_relation = main_methods.addRelationDynamics(water_inner);
        auto &wall_update_complex_relation = main_methods.addRelationDynamics(wall_inner, wall_contact);

        auto &random_cylinder_particles = main_methods.addStateDynamics<RandomizeParticlePositionCK>(wall);
        auto &random_water_body_particles = main_methods.addStateDynamics<RandomizeParticlePositionCK>(water_body);

        auto &water_relaxation_residual =
            main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(water_inner)
                .addPostStateDynamics<LevelsetKernelGradientIntegral>(water_body, water_level_set_shape);
        auto &water_relaxation_scaling = main_methods.addReduceDynamics<RelaxationScalingCK>(water_body);
        auto &water_update_particle_position = main_methods.addStateDynamics<PositionRelaxationCK>(water_body);
        auto &water_level_set_bounding = main_methods.addStateDynamics<LevelsetBounding>(near_water_surface);

        auto &wall_relaxation_residual =
            main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(wall_inner)
                .addPostContactInteraction<Boundary, NoKernelCorrectionCK>(wall_contact)
                .addPostStateDynamics<LevelsetKernelGradientIntegral>(wall, outer_level_set_shape);
        auto &wall_relaxation_scaling = main_methods.addReduceDynamics<RelaxationScalingCK>(wall);
        auto &wall_update_particle_position = main_methods.addStateDynamics<PositionRelaxationCK>(wall);
        auto &wall_level_set_bounding = main_methods.addStateDynamics<LevelsetBounding>(near_wall_outer_surface);
        //----------------------------------------------------------------------
        //	Run on CPU after relaxation finished and output results.
        //----------------------------------------------------------------------
        auto &wall_normal_direction = host_methods.addStateDynamics<NormalFromSubShapeAndOpCK>(wall, "InnerBoundary");
        //----------------------------------------------------------------------
        //	Define simple file input and outputs functions.
        //----------------------------------------------------------------------
        auto &body_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(relaxation_system);
        body_state_recorder.addToWrite<Vecd>(wall, "NormalDirection");
        auto &write_particle_reload_files = main_methods.addIODynamics<ReloadParticleIOCK>(StdVec<SPHBody *>{&wall, &water_body});
        write_particle_reload_files.addToReload<Vecd>(wall, "NormalDirection");
        //----------------------------------------------------------------------
        //	Prepare the simulation with cell linked list, configuration
        //	and case specified initial condition if necessary.
        //----------------------------------------------------------------------
        random_cylinder_particles.exec();
        random_water_body_particles.exec();
        //----------------------------------------------------------------------
        //	First output before the simulation.
        //----------------------------------------------------------------------
        body_state_recorder.writeToFile(0);
        //----------------------------------------------------------------------
        //	Particle relaxation time stepping start here.
        //----------------------------------------------------------------------
        int ite_p = 0;
        while (ite_p < 2000)
        {
            water_body_cell_linked_list.exec();
            water_update_inner_relation.exec();

            water_relaxation_residual.exec();
            Real water_body_relaxation_step = water_relaxation_scaling.exec();
            water_update_particle_position.exec(water_body_relaxation_step);
            water_level_set_bounding.exec();

            wall_cell_linked_list.exec();
            wall_update_complex_relation.exec();
            wall_relaxation_residual.exec();
            Real wall_relaxation_step = wall_relaxation_scaling.exec();
            wall_update_particle_position.exec(wall_relaxation_step);
            wall_level_set_bounding.exec();

            ite_p += 1;
            if (ite_p % 100 == 0)
            {
                std::cout << std::fixed << std::setprecision(9) << "Relaxation steps N = " << ite_p << "\n";
                body_state_recorder.writeToFile(ite_p);
            }
        }
        std::cout << "The physics relaxation process finish !" << std::endl;
        wall_normal_direction.exec();
        write_particle_reload_files.writeToFile();

        if (!sph_system.ReloadParticles())
        {
            return 0;
        }
        else
        {
            std::cout << "To reload particles and start the main simulation." << std::endl;
        }
    }
    FluidBody water_body(sph_system, water_body_shape);
    water_body.defineMatterMaterial<WeaklyCompressibleFluid>(rho0_f, c_f);
    water_body.addMaterialProperty<Viscosity>(mu_f);
    ParticleBuffer<ReserveSizeFactor> particle_buffer(0.5);
    water_body.generateParticlesWithReserve<BaseParticles, Reload>(particle_buffer, water_body.Name());

    SolidBody wall(sph_system, wall_body_shape);
    wall.defineMatterMaterial<Solid>();
    wall.generateParticles<BaseParticles, Reload>(wall.Name())
        .reloadExtraVariable<Vecd>("NormalDirection");
    // Add observer
    {
        int num_points = 15;
        // Avoid deploy observer too close to wall
        Real y_start = 2.0 * global_resolution;
        Real y_end = DH - 2.0 * global_resolution;
        Real z = 0.5 * DH;
        Real total_range = y_end - y_start;
        Real dy = total_range / (num_points - 1);

        for (int i = 0; i < num_points; ++i)
        {
            Real y_i = y_start + i * dy;
            observer_location.push_back(Vec3d(0.5 * DL, y_i, z));
        }
    }

    ObserverBody velocity_observer(sph_system, "VelocityObserver");
    velocity_observer.generateParticles<ObserverParticles>(observer_location);
    // //----------------------------------------------------------------------
    // //	Creating body parts.
    // //----------------------------------------------------------------------
    OrientedBoxByCell left_emitter_by_cell(water_body, OrientedBox(xAxis, Transform(left_bidirectional_translation), bidirectional_buffer_halfsize));
    left_emitter_by_cell.writeOrientedBoxToVtp();

    auto default_normal = Vec3d::UnitX();
    auto rotated_normal = -1 * Vec3d::UnitX();
    auto rotation_axis = Vec3d::UnitY();
    auto rot3d = Rotation3d(std::acos(default_normal.dot(rotated_normal)), rotation_axis);
    OrientedBoxByCell right_emitter_by_cell(water_body, OrientedBox(xAxis, Transform(rot3d, right_bidirectional_translation), bidirectional_buffer_halfsize));
    right_emitter_by_cell.writeOrientedBoxToVtp();
    // OrientedBoxByCell right_emitter_by_cell(water_body, OrientedBox(xAxis, Transform(left_bidirectional_translation), bidirectional_buffer_halfsize));
    //----------------------------------------------------------------------
    //	Define body relation map.
    //	The contact map gives the topological connections between the bodies.
    //	Basically the the range of bodies to build neighbor particle lists.
    //  Generally, we first define all the inner relations, then the contact relations.
    // ----------------------------------------------------------------------
    Inner<> water_body_inner(water_body);
    Contact<> water_wall_contact(water_body, wall);
    Contact<> velocity_observer_contact(velocity_observer, water_body);
    //----------------------------------------------------------------------
    // Combined relations built from basic relations
    // which is only used for update configuration.
    //----------------------------------------------------------------------
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> water_cell_linked_list(water_body);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> wall_cell_linked_list(wall);
    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>> water_body_update_complex_relation(water_body_inner, water_wall_contact);
    UpdateRelation<MainExecutionPolicy, Contact<>> fluid_observer_contact_relation(velocity_observer_contact);
    ParticleSortCK<MainExecutionPolicy> particle_sort(water_body);
    //----------------------------------------------------------------------
    // Define the numerical methods used in the simulation.
    // Note that there may be data dependence on the sequence of constructions.
    // Generally, the geometric models or simple objects without data dependencies,
    // such as gravity, should be initiated first.
    // Then the major physical particle dynamics model should be introduced.
    // Finally, the auxiliary models such as time step estimator, initial condition,
    // boundary condition and other constraints should be defined.
    //----------------------------------------------------------------------
    StateDynamics<MainExecutionPolicy, fluid_dynamics::AdvectionStepSetup> water_advection_step_setup(water_body);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::UpdateParticlePosition> water_update_particle_position(water_body);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::FreeSurfaceIndicationComplexSpatialTemporalCK>
        fluid_boundary_indicator(water_body_inner, water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, LinearCorrectionMatrixComplex>
        fluid_linear_correction_matrix(DynamicsArgs(water_body_inner, 0.5), water_wall_contact);
    StateDynamics<MainExecutionPolicy, LinearCorrectionMatrixScope<SPHBody, BulkParticles>>
        fluid_linear_correction_scope(water_body);        
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep1stHalfWithWallRiemannCorrectionCK>
        fluid_acoustic_step_1st_half(water_body_inner, water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticStep2ndHalfWithWallNoRiemannCK>
        fluid_acoustic_step_2nd_half(water_body_inner, water_wall_contact);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::CompressionSummation<Inner<>, Contact<>>>
        fluid_density_summation(water_body_inner, water_wall_contact);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::DensityRegularization<SPHBody, WeaklyCompressibleFluid, Internal, ExcludeBufferParticles>>
        fluid_density_regularization(water_body);
    InteractionDynamicsCK<MainExecutionPolicy, KernelGradientIntegralCorrectedComplex> kernel_gradient_integral(water_body_inner, water_wall_contact);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::TransportVelocityCorrectionCK<SPHBody, TruncatedLinear, BulkParticles>> transport_correction(water_body);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionTimeStepCK> fluid_advection_time_step(water_body, U_f);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticTimeStepCK<WeaklyCompressibleFluid>> fluid_acoustic_time_step(water_body);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::ViscousForceWithWallCK>
        fluid_viscous_force(water_body_inner, water_wall_contact);
    fluid_dynamics::BidirectionalBoundaryCK<MainExecutionPolicy, LinearCorrectionCK, InflowVelocityPrescribed>
        bidirectional_velocity_condition_left(left_emitter_by_cell, DH, U_f, mu_f);
    fluid_dynamics::BidirectionalBoundaryCK<MainExecutionPolicy, LinearCorrectionCK, PressurePrescribed<WeaklyCompressibleFluid>>
        bidirectional_pressure_condition_right(right_emitter_by_cell, Outlet_pressure);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::OutflowParticleDeletion> out_flow_particle_deletion(water_body);
    //----------------------------------------------------------------------
    //	Define the methods for I/O operations, observations
    //	and regression tests of the simulation.
    //----------------------------------------------------------------------
    BodyStatesRecordingToVtpCK<MainExecutionPolicy> body_states_recording(sph_system);
    body_states_recording.addToWrite<Real>(water_body, "Pressure");
    body_states_recording.addToWrite<int>(water_body, "BufferIndicator");
    body_states_recording.addToWrite<int>(water_body, "Indicator");
    body_states_recording.addToWrite<Vecd>(wall, "NormalDirection");
    ObservedQuantityRecording<MainExecutionPolicy, Vec3d, RestoringCorrection> write_centerline_velocity(velocity_observer_contact, "Velocity");
    //----------------------------------------------------------------------
    //	Prepare the simulation with cell linked list, configuration
    //	and case specified initial condition if necessary.
    //----------------------------------------------------------------------
    water_cell_linked_list.exec();
    wall_cell_linked_list.exec();
    water_body_update_complex_relation.exec();
    fluid_observer_contact_relation.exec();
    fluid_boundary_indicator.exec();
    bidirectional_velocity_condition_left.tagBufferParticles();
    bidirectional_pressure_condition_right.tagBufferParticles();
    //----------------------------------------------------------------------
    //	Setup for time-stepping control
    //----------------------------------------------------------------------
    SingleVariable<Real> *sv_physical_time = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    size_t number_of_iterations = 0;
    size_t screen_output_interval = 100;
    size_t observation_sample_interval = screen_output_interval * 2;
    Real end_time = 2.0;
    Real output_interval = 0.25;
    //----------------------------------------------------------------------
    //	Statistics for CPU time
    //----------------------------------------------------------------------
    TickCount tick_start = TickCount::now();
    TimeInterval interval_io;
    TimeInterval interval_outer_loop;
    TimeInterval interval_inner_loop;
    TimeInterval interval_updating_configuration;
    TickCount tick_instance;
    //----------------------------------------------------------------------
    //	First output before the main loop.
    //----------------------------------------------------------------------
    body_states_recording.writeToFile();
    write_centerline_velocity.writeToFile(number_of_iterations);
    //----------------------------------------------------------------------
    //	Main loop starts here.
    //----------------------------------------------------------------------
    while (sv_physical_time->getValue() < end_time)
    {
        Real integration_time = 0.0;
        /** Integrate time (loop) until the next output time. */
        while (integration_time < output_interval)
        {
            tick_instance = TickCount::now();
            fluid_density_summation.exec();
            fluid_density_regularization.exec();
            water_advection_step_setup.exec();
            fluid_linear_correction_matrix.exec();
            kernel_gradient_integral.exec();
            transport_correction.exec();
            fluid_viscous_force.exec();
            Real advection_dt = fluid_advection_time_step.exec();
            interval_outer_loop += TickCount::now() - tick_instance;

            tick_instance = TickCount::now();
            Real relaxation_time = 0.0;
            Real acoustic_dt = 0.0;
            while (relaxation_time < advection_dt)
            {
                acoustic_dt = SMIN(fluid_acoustic_time_step.exec(), advection_dt);
                fluid_acoustic_step_1st_half.exec(acoustic_dt);
                bidirectional_velocity_condition_left.applyBoundaryCondition(acoustic_dt);
                bidirectional_pressure_condition_right.applyBoundaryCondition(acoustic_dt);
                fluid_acoustic_step_2nd_half.exec(acoustic_dt);
                relaxation_time += acoustic_dt;
                integration_time += acoustic_dt;
                sv_physical_time->incrementValue(acoustic_dt);
            }
            water_update_particle_position.exec();
            interval_inner_loop += TickCount::now() - tick_instance;

            tick_instance = TickCount::now();
            if (number_of_iterations % screen_output_interval == 0)
            {
                std::cout << std::fixed << std::setprecision(9) << "N=" << number_of_iterations << "	Time = "
                          << sv_physical_time->getValue()
                          << "	Dt = " << advection_dt << "	dt = " << acoustic_dt << "\n";
                if (number_of_iterations % observation_sample_interval == 0 && number_of_iterations != sph_system.RestartStep())
                {
                    write_centerline_velocity.writeToFile(number_of_iterations);
                }
            }
            interval_io += TickCount::now() - tick_instance;
            number_of_iterations++;

            tick_instance = TickCount::now();
            bidirectional_velocity_condition_left.injectParticles();
            bidirectional_pressure_condition_right.injectParticles();
            bidirectional_velocity_condition_left.indicateOutFlowParticles();
            bidirectional_pressure_condition_right.indicateOutFlowParticles();
            out_flow_particle_deletion.exec();
            /** Update cell linked list and configuration. */
            if (number_of_iterations % 100 == 0 && number_of_iterations != 1)
            {
                particle_sort.exec();
            }
            water_cell_linked_list.exec();
            water_body_update_complex_relation.exec();
            fluid_observer_contact_relation.exec();
            interval_updating_configuration += TickCount::now() - tick_instance;
            fluid_boundary_indicator.exec();
            bidirectional_velocity_condition_left.tagBufferParticles();
            bidirectional_pressure_condition_right.tagBufferParticles();
            interval_updating_configuration += TickCount::now() - tick_instance;
        }

        tick_instance = TickCount::now();
        body_states_recording.writeToFile();
        fluid_observer_contact_relation.exec();
        interval_io += TickCount::now() - tick_instance;
    }

    TimeInterval tt = TickCount::now() - tick_start - interval_io;
    std::cout << "Total wall time for computation: " << tt.seconds()
              << " seconds." << std::endl;
    std::cout << std::fixed << std::setprecision(9) << "interval_computing_time_step ="
              << interval_outer_loop.seconds() << "\n";
    std::cout << std::fixed << std::setprecision(9) << "interval_computing_pressure_relaxation = "
              << interval_inner_loop.seconds() << "\n";
    std::cout << std::fixed << std::setprecision(9) << "interval_updating_configuration = "
              << interval_updating_configuration.seconds() << "\n";
    //----------------------------------------------------------------------
    //	GTest-based validation against analytical solution
    //----------------------------------------------------------------------
    // Get the velocity data from the observer body particles
    auto observer_vel = velocity_observer.getBaseParticles().getVariableDataByName<Vec3d>("Velocity");
    // Validate observer velocities against analytical Poiseuille profile
    // Convert the pointer to a std::vector using the number of observer particles.
    std::vector<Vec3d> observer_vel_vec(observer_vel, observer_vel + observer_location.size());
    return velocity_validation(observer_location, observer_vel_vec, poiseuille_3d_u_steady, error_tolerance, U_f);
}
