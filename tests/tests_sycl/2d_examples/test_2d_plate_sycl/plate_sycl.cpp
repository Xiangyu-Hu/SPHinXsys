/**
 * @file 	plate_sycl.cpp
 * @brief 	Computing-kernel version of test_2d_plate:
 *          2D plate clamped at both ends under a point force.
 */
#include "sphinxsys.h"

using namespace SPH;
//----------------------------------------------------------------------
//	Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real PL = 10.0;                                      /** Length of the square plate. */
Vec2d n_0 = Vec2d(0.0, 1.0);                         /** Pseudo-normal. */
Real thickness = 1.0;                                /** Thickness of the square plate. */
int particle_number = 40;                            /** Particle number in the direction of the length */
Real global_resolution = PL / (Real)particle_number; /** Initial reference particle spacing. */
int BWD = 1;                                         /** Number of boundary particle layers. */
Real BW = global_resolution * (Real)BWD;             /** Boundary width. */
BoundingBoxd system_domain_bounds(Vec2d(-BW, -0.5 * global_resolution), Vec2d(PL + BW, 0.5 * global_resolution));
StdVec<Vecd> observation_location = {Vecd(0.5 * PL, 0.0)};
//----------------------------------------------------------------------
//	Material properties and damping.
//----------------------------------------------------------------------
Real rho0_s = 1.0;                 /** Normalized density. */
Real Youngs_modulus = 1.3024653e6; /** Normalized Youngs Modulus. */
Real poisson = 0.3;                /** Poisson ratio. */
Real physical_viscosity = 400.0;   /** Physical damping. */
//----------------------------------------------------------------------
//	Point forces properties.
//----------------------------------------------------------------------
Real F_full = 50.0e3;
std::vector<Vecd> point_force{Vec2d(0.0, F_full)};
std::vector<Vecd> reference_position{Vec2d(0.5 * PL, 0.0)};
Real time_to_full_external_force = 0.05;
//----------------------------------------------------------------------
//	Particle generator and boundary geometry.
//----------------------------------------------------------------------
namespace SPH
{
class Plate;
template <>
class ParticleGenerator<SurfaceParticles, Plate> : public ParticleGenerator<SurfaceParticles>
{
  public:
    explicit ParticleGenerator(SPHBody &sph_body, SurfaceParticles &surface_particles)
        : ParticleGenerator<SurfaceParticles>(sph_body, surface_particles) {};
    virtual void prepareGeometricData() override
    {
        for (int i = 0; i < (particle_number + 2 * BWD); i++)
        {
            Real x = global_resolution * i - BW + global_resolution * 0.5;
            addPositionAndVolumetricMeasure(Vecd(x, 0.0), global_resolution);
            addSurfaceProperties(n_0, thickness);
        }
    };
};

class BoundaryGeometry : public BodyPartByParticle
{
  public:
    BoundaryGeometry(SPHBody &body) : BodyPartByParticle(body)
    {
        TaggingParticleMethod tagging_particle_method = std::bind(&BoundaryGeometry::tagManually, this, _1);
        tagParticles(tagging_particle_method);
    };
    virtual ~BoundaryGeometry() {};

  private:
    bool tagManually(size_t index_i)
    {
        return base_particles_.ParticlePositions()[index_i][0] < 0.0 ||
               base_particles_.ParticlePositions()[index_i][0] > PL;
    };
};
} // namespace SPH
//----------------------------------------------------------------------
//	Main program starts here.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    //----------------------------------------------------------------------
    //	Build up the environment of the SPH system.
    //----------------------------------------------------------------------
    SPHSystem sph_system(system_domain_bounds, global_resolution);
#ifdef BOOST_AVAILABLE
    sph_system.handleCommandlineOptions(ac, av);
#endif
    //----------------------------------------------------------------------
    //	Creating bodies with corresponding materials and particles.
    //----------------------------------------------------------------------
    auto &plate_shape = sph_system.addShape<DefaultShape>("PlateBody");
    auto &plate_body = sph_system.addBody<SolidBody>(plate_shape);
    plate_body.defineMatterMaterial<SaintVenantKirchhoffSolid>(rho0_s, Youngs_modulus, poisson);
    plate_body.generateParticles<SurfaceParticles, Plate>();
    auto &boundary_geometry = plate_body.addBodyPart<BoundaryGeometry>();

    auto &plate_observer = sph_system.addBody<ObserverBody>("PlateObserver");
    plate_observer.generateParticles<ObserverParticles>(observation_location);
    //----------------------------------------------------------------------
    //	Define body relation map (Lagrangian, built once).
    //----------------------------------------------------------------------
    auto &plate_body_inner = sph_system.addInnerRelation(plate_body, ConfigType::Lagrangian);
    auto &plate_observer_contact = sph_system.addContactRelation(plate_observer, plate_body, ConfigType::Lagrangian);
    //----------------------------------------------------------------------
    //	Define the numerical methods used in the simulation.
    //----------------------------------------------------------------------
    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.getMainMethodContainer();

    ParticleDynamicsGroup lagrangian_configuration;
    lagrangian_configuration.add(&main_methods.addCellLinkedListDynamics(plate_body));
    lagrangian_configuration.add(&main_methods.addRelationDynamics(plate_body_inner));
    lagrangian_configuration.add(&main_methods.addRelationDynamics(plate_observer_contact));
    auto &corrected_configuration =
        main_methods.addInteractionDynamics<thin_structure_dynamics::ShellCorrectConfigurationCK>(plate_body_inner);

    auto &apply_point_force = main_methods.addStateDynamics<solid_dynamics::DistributingPointForcesCK>(
        plate_body, point_force, reference_position, time_to_full_external_force, global_resolution);
    auto &stress_relaxation_first_half = main_methods.addInteractionDynamicsOneLevel<
        thin_structure_dynamics::ShellStressRelaxationFirstHalfCK>(plate_body_inner, 3, true);
    auto &stress_relaxation_second_half = main_methods.addInteractionDynamicsOneLevel<
        thin_structure_dynamics::ShellStressRelaxationSecondHalfCK>(plate_body_inner);
    auto &constrain_velocity = main_methods.addStateDynamics<ConstantConstraintCK, Vecd>(
        boundary_geometry, "Velocity", Vecd::Zero());
    auto &constrain_angular_velocity = main_methods.addStateDynamics<ConstantConstraintCK, Vecd>(
        boundary_geometry, "AngularVelocity", Vecd::Zero());
    auto &computing_time_step_size =
        main_methods.addReduceDynamics<thin_structure_dynamics::ShellAcousticTimeStepCK>(plate_body);
    /** Damping with random choice, ratio 0.2 and fixed seeds. */
    using PlateDamping = DampingWithRandomChoiceCK<DampingPairwiseInnerCK<
        MainExecutionPolicy, Vecd, std::remove_reference_t<decltype(plate_body_inner)>>>;
    PlateDamping plate_position_damping(0.2, 1, plate_body_inner, "Velocity", physical_viscosity);
    PlateDamping plate_rotation_damping(0.2, 2, plate_body_inner, "AngularVelocity", physical_viscosity);
    //----------------------------------------------------------------------
    //	Define the methods for I/O operations and observations of the simulation.
    //----------------------------------------------------------------------
    auto &write_states = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(sph_system);
    write_states.addToWrite<Vecd>(plate_body, "ForcePrior");
    auto &write_plate_max_displacement = main_methods.addObserveRegression<
        RegressionTestDynamicTimeWarping, Vecd>(plate_observer_contact, "Position");
    //----------------------------------------------------------------------
    //	Prepare the simulation with cell linked list, configuration
    //	and case specified initial condition if necessary.
    //----------------------------------------------------------------------
    lagrangian_configuration.exec();
    corrected_configuration.exec();
    //----------------------------------------------------------------------
    //	First output before the main loop.
    //----------------------------------------------------------------------
    write_states.writeToFile(0);
    write_plate_max_displacement.writeToFile(0);
    //----------------------------------------------------------------------
    //	Basic control parameters for time stepping.
    //----------------------------------------------------------------------
    SingleVariable<Real> *sv_physical_time = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    int ite = 0;
    Real end_time = 0.8;
    Real output_period = end_time / 100.0;
    Real dt = 0.0;
    TickCount t1 = TickCount::now();
    TimeInterval interval;
    //----------------------------------------------------------------------
    //	Main loop of time stepping starts here.
    //----------------------------------------------------------------------
    while (sv_physical_time->getValue() < end_time)
    {
        Real integral_time = 0.0;
        while (integral_time < output_period)
        {
            if (ite % 1000 == 0)
            {
                std::cout << "N=" << ite << " Time: "
                          << sv_physical_time->getValue() << "	dt: " << dt << "\n";
            }
            apply_point_force.exec(dt);
            stress_relaxation_first_half.exec(dt);
            constrain_velocity.exec(dt);
            constrain_angular_velocity.exec(dt);
            plate_position_damping.exec(dt);
            plate_rotation_damping.exec(dt);
            constrain_velocity.exec(dt);
            constrain_angular_velocity.exec(dt);
            stress_relaxation_second_half.exec(dt);

            ite++;
            dt = computing_time_step_size.exec();
            integral_time += dt;
            sv_physical_time->incrementValue(dt);
        }
        write_plate_max_displacement.writeToFile(ite);
        TickCount t2 = TickCount::now();
        write_states.writeToFile();
        interval += TickCount::now() - t2;
    }
    TimeInterval tt = TickCount::now() - t1 - interval;
    std::cout << "Total wall time for computation: " << tt.seconds() << " seconds." << std::endl;

    if (sph_system.GenerateRegressionData())
    {
        write_plate_max_displacement.generateDataBase(0.005);
    }
    else
    {
        write_plate_max_displacement.testResult();
    }

    return 0;
}
