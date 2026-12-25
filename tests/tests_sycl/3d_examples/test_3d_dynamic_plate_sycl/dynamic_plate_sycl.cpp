/**
 * @file 	dynamic_plate_sycl.cpp
 * @brief 	Computing-kernel version of test_3d_dynamic_plate:
 *          square plate under a stepping load.
 */
#include "sphinxsys.h"

using namespace SPH;
//----------------------------------------------------------------------
//	Basic geometry parameters and numerical setup.
//----------------------------------------------------------------------
Real PL = 0.254;                                        /** Length of the square plate. */
Real PH = 0.254;                                        /** Width of the square plate. */
Real PT = 0.0127;                                       /** Thickness of the square plate. */
Vec3d n_0 = Vec3d(0.0, 0.0, 1.0);                       /** Pseudo-normal. */
int particle_number = 40;                               /** Particle number in the direction of the length */
Real particle_spacing_ref = PL / (Real)particle_number; /** Initial reference particle spacing. */
int BWD = 1;                                            /** Number of boundary particle layers. */
Real BW = particle_spacing_ref * (Real)BWD;             /** Boundary width. */
BoundingBoxd system_domain_bounds(Vec3d(-BW, -BW, -0.5 * particle_spacing_ref),
                                  Vec3d(PL + BW, PH + BW, 0.5 * particle_spacing_ref));
StdVec<Vecd> observation_location = {Vecd(0.5 * PL, 0.5 * PH, 0.0), Vecd(-BW, -BW, 0.0)};
//----------------------------------------------------------------------
//	Material properties and load.
//----------------------------------------------------------------------
Real rho0_s = 1.0;             /** Normalized density. */
Real Youngs_modulus = 68.94e9; /** Normalized Youngs Modulus. */
Real poisson = 0.3;            /** Poisson ratio. */
Real q = 2068427.0;            /** Total distributed load. */
Real time_to_full_external_force = 0.0;
Real gravitational_acceleration = 0.0;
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
            for (int j = 0; j < (particle_number + 2 * BWD); j++)
            {
                Real x = particle_spacing_ref * i - BW + particle_spacing_ref * 0.5;
                Real y = particle_spacing_ref * j - BW + particle_spacing_ref * 0.5;
                addPositionAndVolumetricMeasure(Vecd(x, y, 0), particle_spacing_ref * particle_spacing_ref);
                addSurfaceProperties(n_0, PT);
            }
        }
    }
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
               base_particles_.ParticlePositions()[index_i][1] < 0.0 ||
               base_particles_.ParticlePositions()[index_i][0] > PL ||
               base_particles_.ParticlePositions()[index_i][1] > PH;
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
    SPHSystem sph_system(system_domain_bounds, particle_spacing_ref);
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

    Vec3d full_load(0.0, 0.0, q / (PT * rho0_s) - gravitational_acceleration);
    auto &apply_external_force = main_methods.addStateDynamics<GravityForceCK<IncreaseToFullGravity>>(
        plate_body, full_load, time_to_full_external_force);
    auto &stress_relaxation_first_half = main_methods.addInteractionDynamicsOneLevel<
        thin_structure_dynamics::ShellStressRelaxationFirstHalfCK>(plate_body_inner);
    auto &stress_relaxation_second_half = main_methods.addInteractionDynamicsOneLevel<
        thin_structure_dynamics::ShellStressRelaxationSecondHalfCK>(plate_body_inner);
    auto &constrain_holder = main_methods.addStateDynamics<FixBodyPartConstraintCK>(boundary_geometry);
    auto &computing_time_step_size =
        main_methods.addReduceDynamics<thin_structure_dynamics::ShellAcousticTimeStepCK>(plate_body);
    //----------------------------------------------------------------------
    //	Define the methods for I/O operations and observations of the simulation.
    //----------------------------------------------------------------------
    auto &write_states = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(sph_system);
    write_states.addToWrite<Vec3d>(plate_body, "ForcePrior");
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
    Real end_time = 4.0e-5;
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
            if (ite % 100 == 0)
            {
                std::cout << "N=" << ite << " Time: "
                          << sv_physical_time->getValue() << "	dt: " << dt << "\n";
            }
            apply_external_force.exec();
            stress_relaxation_first_half.exec(dt);
            constrain_holder.exec(dt);
            stress_relaxation_second_half.exec(dt);

            ite++;
            dt = computing_time_step_size.exec();
            integral_time += dt;
            sv_physical_time->incrementValue(dt);
        }
        write_plate_max_displacement.writeToFile(ite);
        TickCount t2 = TickCount::now();
        write_states.writeToFile(ite);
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
