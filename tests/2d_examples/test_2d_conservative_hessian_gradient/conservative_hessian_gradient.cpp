/**
 * @file 	conservative_hessian_gradient.cpp
 * @brief 	Pairwise (conservative) form of the LinearGradient and of the Hessian-based gradient.
 * @details	Every difference-form gradient can be written as g_i = sum_j omega_ij (psi_i - psi_j). With the
 * 			reverse weight of the neighbor, omega~_ji = (V_j / V_i) omega_ji, the conservative form is
 * 			g^cons_i = sum_j (psi_i omega~_ji - psi_j omega_ij) = g_i + psi_i Z_i,   Z_i = sum_j (omega~_ji - omega_ij),
 * 			and sum_i V_i g^cons_i = 0 exactly. For LinearGradient, omega_ij = -V_j B_i gradW_ij and Z = R_B =
 * 			sum_j V_j (B_i + B_j) gradW_ij. For the Hessian-based gradient (SecondOrderGradient), with
 * 			e = e_ij, r = r_ij, S = (x^2, y^2, xy) of r, beta_i = (B_i e) . r / |r|^4,
 * 			T_i = sum_j dW_ij V_j beta_i S r^T,
 * 			C_i = (I + G_i^T M_i^-1 T_i) B_i,   Q_i = G_i^T M_i^-1 (G: DisplacementMatrixGradient, M^-1: the
 * 			stored HessianCorrectionMatrix),
 * 			omega_ij = -dW_ij V_j (C_i e + beta_i Q_i S),   omega~_ji = dW_ij V_j (C_j e - beta_j Q_j S).
 * 			The linear form is the special case C = B, Q = 0.
 * 			The new dynamics use the CK relation, so that they share the (tabulated) kernel with the correction
 * 			matrices of the library. The particles are a lattice with a seeded random shift, not relaxed.
 * 			Four tests, each for equal and for random particle volumes (0.6 - 1.4 dp^2):
 * 			1) the closed-form weights give the gradient of LinearGradient and of SecondOrderGradient,
 * 			2) the conservative forms conserve sum V g, the difference forms do not; also for every pair the flux
 * 			F_ij = V_i (psi_i omega~_ji - psi_j omega_ij) satisfies F_ij + F_ji = 0 and j is in the list of i only if
 * 			i is in the list of j,
 * 			3) accuracy in the disk |x| <= 0.45, where the error of a conservative form for a constant field is |Z|;
 * 			the dimensionless zero-order defect h |Z| (max and RMS in that disk) is reported,
 * 			4) g^cons - g = psi Z, and Z of the linear form is R_B of KernelGradientIntegral (that class gives -R_B).
 * 			Optional environment variable: GRADIENT_DP (particle spacing, default 0.05).
 */
#include "sphinxsys.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <gtest/gtest.h>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include "pairwise_gradient.h"
using namespace SPH;
//----------------------------------------------------------------------
//	Basic parameters.
//----------------------------------------------------------------------
const Real circle_radius = 1.0;
Real particle_spacing = 0.05;
constexpr Real jitter_ratio = 0.25;
constexpr unsigned jitter_seed = 1234;
constexpr unsigned volume_seed = 4321;
constexpr Real core_radius = 0.45; // accuracy is evaluated in this disk
constexpr Real bump_radius = 0.8;  // support of the compact field of the conservation test
using MainExecutionPolicy = execution::ParallelPolicy;
class CircleBody : public ComplexShape
{
  public:
    explicit CircleBody(const std::string &shape_name) : ComplexShape(shape_name)
    {
        add<GeometricShapeBall>(Vecd::Zero(), circle_radius);
    }
};
//----------------------------------------------------------------------
//	Test fields and their gradients.
//----------------------------------------------------------------------
struct TestField
{
    const char *name;
    Real (*value)(const Vecd &);
    Vecd (*gradient)(const Vecd &);
};
Real constantValue(const Vecd &) { return 1.0; }
Vecd constantGradient(const Vecd &) { return Vecd::Zero(); }
Real linearValue(const Vecd &x) { return 0.3 * x[0] - 0.7 * x[1]; }
Vecd linearGradient(const Vecd &) { return Vecd(0.3, -0.7); }
Real quadraticValue(const Vecd &x)
{
    return 0.3 * x[0] - 0.7 * x[1] + 0.5 * x[0] * x[0] - 0.4 * x[1] * x[1] + 0.8 * x[0] * x[1];
}
Vecd quadraticGradient(const Vecd &x) { return Vecd(0.3 + x[0] + 0.8 * x[1], -0.7 - 0.8 * x[1] + 0.8 * x[0]); }
Real smoothValue(const Vecd &x) { return std::sin(3.0 * x[0]) * std::cos(2.0 * x[1]); }
Vecd smoothGradient(const Vecd &x)
{
    return Vecd(3.0 * std::cos(3.0 * x[0]) * std::cos(2.0 * x[1]), -2.0 * std::sin(3.0 * x[0]) * std::sin(2.0 * x[1]));
}
Real bumpValue(const Vecd &x)
{
    const Real q = x.squaredNorm() / (bump_radius * bump_radius);
    return q < 1.0 ? std::pow(1.0 - q, 4) : 0.0;
}
Vecd bumpGradient(const Vecd &) { return Vecd::Zero(); } // not used, the bump is only for the conservation test
const TestField accuracy_fields[4] = {{"Constant", constantValue, constantGradient},
                                      {"Linear", linearValue, linearGradient},
                                      {"Quadratic", quadraticValue, quadraticGradient},
                                      {"Smooth", smoothValue, smoothGradient}};
const TestField bump_field = {"Bump", bumpValue, bumpGradient};
//----------------------------------------------------------------------
//	All gradients of one field at the current particle positions and volumes.
//----------------------------------------------------------------------
struct FieldGradients
{
    StdVec<Vecd> linear_direct, linear_closed, linear_conservative, linear_unmatched, linear_defect;
    StdVec<Vecd> hessian_direct, hessian_closed, hessian_conservative, hessian_unmatched, hessian_defect;
    // max |F_ij + F_ji| and max |F_ij| over all pairs, number of neighbors j of i whose list does not contain i
    Real linear_pair_asymmetry = 0.0, linear_pair_flux = 0.0, hessian_pair_asymmetry = 0.0, hessian_pair_flux = 0.0;
    Real missing_neighbors = 0.0;
};
template <typename DataType>
StdVec<DataType> copyParticleVariable(BaseParticles &particles, const std::string &name, size_t total_particles)
{
    DataType *data = particles.getVariableDataByName<DataType>(name);
    return StdVec<DataType>(data, data + total_particles);
}
const Real not_a_number = std::numeric_limits<Real>::quiet_NaN();
// SMAX would drop a NaN as soon as a finite value follows, so here a value which is not finite is returned
Real maxOfVariable(BaseParticles &particles, const std::string &name, size_t total_particles)
{
    const Real *data = particles.getVariableDataByName<Real>(name);
    Real value = 0.0;
    for (size_t i = 0; i != total_particles; ++i)
    {
        if (!std::isfinite(data[i]))
            return not_a_number;
        value = SMAX(value, data[i]);
    }
    return value;
}
Real sumOfVariable(BaseParticles &particles, const std::string &name, size_t total_particles)
{
    const Real *data = particles.getVariableDataByName<Real>(name);
    return std::accumulate(data, data + total_particles, Real(0.0));
}
// numerator / denominator; a denominator which is not finite or too small is reported and gives NaN, so that
// every check which uses the ratio fails
Real normalized(Real numerator, Real denominator, const char *what)
{
    if (!std::isfinite(denominator) || !(denominator > 1.0e-12))
    {
        std::cerr << "Normalization denominator of " << what << " is " << denominator << ", not usable." << std::endl;
        return not_a_number;
    }
    const Real value = numerator / denominator;
    return std::isfinite(value) ? value : not_a_number;
}
// The correction matrices and the weight matrices must be up to date. LinearGradient and SecondOrderGradient write
// the same variable, so each result is copied right after its operator has been executed.
FieldGradients computeGradients(Inner<> &inner_relation, BaseParticles &particles, const std::string &name)
{
    InteractionDynamicsCK<MainExecutionPolicy, LinearGradient<Inner<Real>>>
        linear_gradient(DynamicsArgs(inner_relation, name));
    InteractionDynamicsCK<MainExecutionPolicy, Hessian<Inner<Real>>>
        hessian(DynamicsArgs(inner_relation, name));
    InteractionDynamicsCK<MainExecutionPolicy, SecondOrderGradient<Inner<Real>>>
        second_order_gradient(DynamicsArgs(inner_relation, name));
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseGradient<Inner<>>> linear_pairwise(inner_relation, name, "Linear");
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseGradient<Inner<>>> hessian_pairwise(inner_relation, name, "Hessian");

    const size_t total_particles = particles.TotalRealParticles();
    FieldGradients g;
    linear_gradient.exec();
    g.linear_direct = copyParticleVariable<Vecd>(particles, name + "Gradient", total_particles);
    hessian.exec();
    second_order_gradient.exec();
    g.hessian_direct = copyParticleVariable<Vecd>(particles, name + "Gradient", total_particles);
    linear_pairwise.exec();
    g.linear_closed = copyParticleVariable<Vecd>(particles, name + "LinearClosed", total_particles);
    g.linear_conservative = copyParticleVariable<Vecd>(particles, name + "LinearConservative", total_particles);
    g.linear_unmatched = copyParticleVariable<Vecd>(particles, name + "LinearUnmatched", total_particles);
    g.linear_defect = copyParticleVariable<Vecd>(particles, name + "LinearDefect", total_particles);
    g.linear_pair_asymmetry = maxOfVariable(particles, name + "LinearPairAsymmetry", total_particles);
    g.linear_pair_flux = maxOfVariable(particles, name + "LinearPairFlux", total_particles);
    g.missing_neighbors = sumOfVariable(particles, name + "LinearMissingNeighbor", total_particles);
    hessian_pairwise.exec();
    g.hessian_closed = copyParticleVariable<Vecd>(particles, name + "HessianClosed", total_particles);
    g.hessian_conservative = copyParticleVariable<Vecd>(particles, name + "HessianConservative", total_particles);
    g.hessian_unmatched = copyParticleVariable<Vecd>(particles, name + "HessianUnmatched", total_particles);
    g.hessian_defect = copyParticleVariable<Vecd>(particles, name + "HessianDefect", total_particles);
    g.hessian_pair_asymmetry = maxOfVariable(particles, name + "HessianPairAsymmetry", total_particles);
    g.hessian_pair_flux = maxOfVariable(particles, name + "HessianPairFlux", total_particles);
    g.missing_neighbors += sumOfVariable(particles, name + "HessianMissingNeighbor", total_particles);
    return g;
}
//----------------------------------------------------------------------
//	Measures.
//----------------------------------------------------------------------
// A value which is not finite makes the result NaN (SMAX would drop a NaN as soon as a finite value follows), and a
// NaN fails every EXPECT_LT, EXPECT_GT and EXPECT_NEAR below.
Real maxNorm(const StdVec<Vecd> &a)
{
    Real value = 0.0;
    for (const Vecd &v : a)
    {
        if (!std::isfinite(v.norm()))
            return not_a_number;
        value = SMAX(value, v.norm());
    }
    return value;
}
Real maxDifference(const StdVec<Vecd> &a, const StdVec<Vecd> &b)
{
    Real value = 0.0;
    for (size_t i = 0; i != a.size(); ++i)
    {
        const Real difference = (a[i] - b[i]).norm();
        if (!std::isfinite(difference))
            return not_a_number;
        value = SMAX(value, difference);
    }
    return value;
}
// |sum_i V_i g_i| / sum_i V_i |g_i|
Real conservationError(const Real *Vol, const StdVec<Vecd> &g, const char *what)
{
    Vecd sum = Vecd::Zero();
    Real scale = 0.0;
    for (size_t i = 0; i != g.size(); ++i)
    {
        sum += Vol[i] * g[i];
        scale += Vol[i] * g[i].norm();
    }
    return normalized(sum.norm(), scale, what);
}
// RMS of |g - reference| in the core disk; a null reference stands for zero
Real coreRms(const Vecd *position, const StdVec<Vecd> &g, const StdVec<Vecd> *reference)
{
    Real sum_square = 0.0;
    size_t count = 0;
    for (size_t i = 0; i != g.size(); ++i)
    {
        if (position[i].norm() > core_radius)
            continue;
        sum_square += (reference == nullptr ? g[i] : g[i] - (*reference)[i]).squaredNorm();
        ++count;
    }
    const Real value = std::sqrt(sum_square / Real(count));
    return std::isfinite(value) ? value : not_a_number;
}
// max |g| in the core disk
Real coreMax(const Vecd *position, const StdVec<Vecd> &g)
{
    StdVec<Vecd> core;
    for (size_t i = 0; i != g.size(); ++i)
        if (position[i].norm() <= core_radius)
            core.push_back(g[i]);
    return maxNorm(core);
}
//----------------------------------------------------------------------
//	Results. Index 0: equal volumes, index 1: random volumes.
//----------------------------------------------------------------------
struct CaseResults
{
    // test 1: max |closed - direct| / max |direct|, smooth field
    Real closed_linear = 0.0, closed_hessian = 0.0;
    // test 2: |sum V g| / sum V |g| for the bump
    Real conservation_linear_difference = 0.0, conservation_linear_conservative = 0.0, conservation_linear_unmatched = 0.0;
    Real conservation_hessian_difference = 0.0, conservation_hessian_conservative = 0.0, conservation_hessian_unmatched = 0.0;
    // test 3: RMS error in the core, fields of accuracy_fields, forms: linear, linear cons., Hessian, Hessian cons.
    Real error[4][4] = {};
    Real rms_defect_linear = 0.0, rms_defect_hessian = 0.0; // RMS of |Z| in the core
    // dimensionless zero-order defect h |Z| in the core, the quantity which a relaxation has to reduce
    Real max_h_defect_linear = 0.0, max_h_defect_hessian = 0.0, rms_h_defect_linear = 0.0, rms_h_defect_hessian = 0.0;
    // test 2: the flux of each pair, max |F_ij + F_ji| / max |F_ij| (smooth field), and the number of neighbors
    // whose own neighbor list does not contain the particle
    Real pair_asymmetry_linear = 0.0, pair_asymmetry_hessian = 0.0, missing_neighbors = 0.0;
    // test 4: max |g_cons - (g + psi Z)| / max |g_cons| for the smooth field, and Z of the linear form against
    // R_B = -KernelGradientIntegral
    Real identity_linear = 0.0, identity_hessian = 0.0, defect_against_kernel_gradient_integral = 0.0;
    size_t particles = 0, core_particles = 0;
    Real matrix_change = 0.0; // max |B - B of equal volumes|, only for random volumes
} results[2];
const char *form_names[4] = {"linear", "linear cons.", "Hessian", "Hessian cons."};
void emit(const char *line) { std::cout << line << std::endl; }
//----------------------------------------------------------------------
//	Google test items. The results are computed in main. The tolerances assume double precision.
//----------------------------------------------------------------------
TEST(ClosedForm, WeightsGiveTheGradientOfTheLibrary)
{
    for (const CaseResults &r : results)
    {
        EXPECT_LT(r.closed_linear, 1.0e-9);
        EXPECT_LT(r.closed_hessian, 1.0e-9);
    }
}
TEST(Conservation, ConservativeFormsConserveDifferenceFormsDoNot)
{
    for (const CaseResults &r : results)
    {
        EXPECT_LT(r.conservation_linear_conservative, 1.0e-12);
        EXPECT_LT(r.conservation_hessian_conservative, 1.0e-12);
        EXPECT_GT(r.conservation_linear_difference, 1.0e-6);
        EXPECT_GT(r.conservation_hessian_difference, 1.0e-6);
    }
    // every pair: F_ij + F_ji = 0, and the neighbor relation is reciprocal
    for (const CaseResults &r : results)
    {
        EXPECT_LT(r.pair_asymmetry_linear, 1.0e-12);
        EXPECT_LT(r.pair_asymmetry_hessian, 1.0e-12);
        EXPECT_EQ(r.missing_neighbors, 0.0);
    }
    // for random volumes the reverse weight must be matched to the volumes
    EXPECT_GT(results[1].conservation_linear_unmatched, 1.0e-6);
    EXPECT_GT(results[1].conservation_hessian_unmatched, 1.0e-6);
    // the correction matrices have been computed again for the random volumes
    EXPECT_GT(results[1].matrix_change, 1.0e-3);
}
TEST(Accuracy, DifferenceFormsAreExactAndConservativeFormsHaveTheErrorZ)
{
    for (const CaseResults &r : results)
    {
        EXPECT_GT(r.core_particles, size_t(0));
        EXPECT_LT(r.error[0][0], 1.0e-12); // constant field, difference forms
        EXPECT_LT(r.error[0][2], 1.0e-12);
        EXPECT_NEAR(r.error[0][1], r.rms_defect_linear, 1.0e-9 * r.rms_defect_linear); // conservative forms: |Z|
        EXPECT_NEAR(r.error[0][3], r.rms_defect_hessian, 1.0e-9 * r.rms_defect_hessian);
        EXPECT_LT(r.error[1][0], 1.0e-6); // linear field, difference forms
        EXPECT_LT(r.error[1][2], 1.0e-6);
        EXPECT_LT(r.error[2][2], 1.0e-6); // quadratic field, the Hessian-based form is exact
        EXPECT_LT(r.error[2][2], r.error[2][0]);
        // the zero-order defect is only reported (its size depends on the arrangement), but it must be finite
        EXPECT_TRUE(std::isfinite(r.max_h_defect_linear) && r.max_h_defect_linear > 0.0);
        EXPECT_TRUE(std::isfinite(r.max_h_defect_hessian) && r.max_h_defect_hessian > 0.0);
        EXPECT_GE(r.max_h_defect_linear, r.rms_h_defect_linear);
        EXPECT_GE(r.max_h_defect_hessian, r.rms_h_defect_hessian);
    }
}
TEST(Identity, ConservativeMinusDifferenceIsFieldTimesDefect)
{
    for (const CaseResults &r : results)
    {
        EXPECT_LT(r.identity_linear, 1.0e-9);
        EXPECT_LT(r.identity_hessian, 1.0e-9);
        EXPECT_LT(r.defect_against_kernel_gradient_integral, 1.0e-9);
    }
}
//----------------------------------------------------------------------
//	The main program.
//----------------------------------------------------------------------
int main(int ac, char *av[])
{
    if (const char *text = std::getenv("GRADIENT_DP"))
    {
        char *end = nullptr;
        const double value = std::strtod(text, &end);
        if (end == text || *end != '\0' || !(value >= 0.005 && value <= 0.2))
        {
            std::cerr << "Invalid value \"" << text << "\" of GRADIENT_DP: expected a number in [0.005, 0.2]." << std::endl;
            return EXIT_FAILURE;
        }
        particle_spacing = Real(value);
    }
    BoundingBoxd system_domain_bounds(Vecd(-1.5 * circle_radius, -1.5 * circle_radius),
                                      Vecd(1.5 * circle_radius, 1.5 * circle_radius));
    SPHSystem sph_system(system_domain_bounds, particle_spacing);
    sph_system.handleCommandlineOptions(ac, av);

    RealBody circle(sph_system, makeShared<CircleBody>("Circle"));
    circle.generateParticles<BaseParticles, Lattice>();
    BaseParticles &particles = circle.getBaseParticles();
    const Real smoothing_length = circle.getSPHAdaptation().ReferenceSmoothingLength();
    for (const TestField &field : accuracy_fields)
        particles.registerStateVariable<Real>(field.name);
    particles.registerStateVariable<Real>(bump_field.name);
    //----------------------------------------------------------------------
    //	Dynamics of the library (CK) and the new ones.
    //----------------------------------------------------------------------
    Inner<> inner_relation(circle);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> cell_linked_list(circle);
    UpdateRelation<MainExecutionPolicy, Inner<>> update_relation(inner_relation);
    InteractionDynamicsCK<MainExecutionPolicy, LinearCorrectionMatrix<Inner<WithUpdate>>>
        linear_correction_matrix(DynamicsArgs(inner_relation, 0.0));
    InteractionDynamicsCK<MainExecutionPolicy, DisplacementMatrixGradient<Inner<>>>
        displacement_matrix_gradient(inner_relation);
    InteractionDynamicsCK<MainExecutionPolicy, HessianCorrectionMatrix<Inner<WithUpdate>>>
        hessian_correction_matrix(DynamicsArgs(inner_relation, 0.0));
    InteractionDynamicsCK<MainExecutionPolicy, KernelGradientIntegral<Inner<LinearCorrectionCK>>>
        kernel_gradient_integral(inner_relation); // -R_B
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseWeightMatrices<Inner<>>> linear_weights(inner_relation, "Linear", false);
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseWeightMatrices<Inner<>>> hessian_weights(inner_relation, "Hessian", true);
    //----------------------------------------------------------------------
    //	Positions: lattice with a seeded random shift. Fields at these positions.
    //----------------------------------------------------------------------
    const size_t total_particles = particles.TotalRealParticles();
    Vecd *position = particles.getVariableDataByName<Vecd>("Position");
    Real *volume = particles.getVariableDataByName<Real>("VolumetricMeasure");
    {
        std::mt19937 generator(jitter_seed);
        std::uniform_real_distribution<Real> distribution(-1.0, 1.0);
        for (size_t i = 0; i != total_particles; ++i)
            for (int k = 0; k != position[i].size(); ++k)
                position[i][k] += jitter_ratio * particle_spacing * distribution(generator);
    }
    for (const TestField &field : accuracy_fields)
    {
        Real *data = particles.getVariableDataByName<Real>(field.name);
        for (size_t i = 0; i != total_particles; ++i)
            data[i] = field.value(position[i]);
    }
    {
        Real *data = particles.getVariableDataByName<Real>(bump_field.name);
        for (size_t i = 0; i != total_particles; ++i)
            data[i] = bump_field.value(position[i]);
    }
    cell_linked_list.exec();
    update_relation.exec();

    std::mt19937 volume_generator(volume_seed);
    std::uniform_real_distribution<Real> volume_distribution(0.6, 1.4);
    const Real equal_volume = volume[0];
    StdVec<Matd> matrix_equal;
    char line[400];
    for (int c = 0; c != 2; ++c)
    {
        CaseResults &r = results[c];
        const bool random_volumes = c == 1;
        for (size_t i = 0; i != total_particles; ++i)
            volume[i] = random_volumes ? particle_spacing * particle_spacing * volume_distribution(volume_generator)
                                       : equal_volume;
        // the correction matrices depend on the volumes: compute them again
        linear_correction_matrix.exec();
        displacement_matrix_gradient.exec();
        hessian_correction_matrix.exec();
        linear_weights.exec();
        hessian_weights.exec();
        kernel_gradient_integral.exec();
        const StdVec<Matd> matrix = copyParticleVariable<Matd>(particles, "LinearCorrectionMatrix", total_particles);
        if (!random_volumes)
            matrix_equal = matrix;
        else
            for (size_t i = 0; i != total_particles; ++i)
                r.matrix_change = SMAX(r.matrix_change, (matrix[i] - matrix_equal[i]).norm());
        const StdVec<Vecd> minus_r_b = copyParticleVariable<Vecd>(particles, "KernelGradientIntegral", total_particles);

        r.particles = total_particles;
        for (size_t i = 0; i != total_particles; ++i)
            r.core_particles += position[i].norm() <= core_radius ? 1 : 0;
        std::snprintf(line, sizeof(line), "\n=== %s: %zu particles (%zu in the core), dp = %g, h = %g ===",
                      random_volumes ? "random volumes 0.6-1.4 dp^2" : "equal volumes", r.particles, r.core_particles,
                      double(particle_spacing), double(smoothing_length));
        emit(line);
        if (random_volumes)
        {
            std::snprintf(line, sizeof(line), "max |B - B(equal volumes)| = %.3e", double(r.matrix_change));
            emit(line);
        }

        // tests 1 and 4 on the smooth field
        const FieldGradients smooth = computeGradients(inner_relation, particles, "Smooth");
        const Real *psi = particles.getVariableDataByName<Real>("Smooth");
        r.closed_linear = normalized(maxDifference(smooth.linear_closed, smooth.linear_direct),
                                     maxNorm(smooth.linear_direct), "closed form vs LinearGradient");
        r.closed_hessian = normalized(maxDifference(smooth.hessian_closed, smooth.hessian_direct),
                                      maxNorm(smooth.hessian_direct), "closed form vs SecondOrderGradient");
        r.pair_asymmetry_linear = normalized(smooth.linear_pair_asymmetry, smooth.linear_pair_flux, "pair flux, linear");
        r.pair_asymmetry_hessian = normalized(smooth.hessian_pair_asymmetry, smooth.hessian_pair_flux, "pair flux, Hessian");
        r.missing_neighbors = smooth.missing_neighbors;
        StdVec<Vecd> linear_rebuilt(total_particles), hessian_rebuilt(total_particles);
        for (size_t i = 0; i != total_particles; ++i)
        {
            linear_rebuilt[i] = smooth.linear_direct[i] + psi[i] * smooth.linear_defect[i];
            hessian_rebuilt[i] = smooth.hessian_direct[i] + psi[i] * smooth.hessian_defect[i];
        }
        r.identity_linear = normalized(maxDifference(smooth.linear_conservative, linear_rebuilt),
                                       maxNorm(smooth.linear_conservative), "identity, linear");
        r.identity_hessian = normalized(maxDifference(smooth.hessian_conservative, hessian_rebuilt),
                                        maxNorm(smooth.hessian_conservative), "identity, Hessian");
        std::snprintf(line, sizeof(line), "1) closed form vs library, max |difference| / max |g|: linear %.3e, Hessian %.3e",
                      double(r.closed_linear), double(r.closed_hessian));
        emit(line);
        std::snprintf(line, sizeof(line), "2) pair flux, max |F_ij + F_ji| / max |F_ij|: linear %.3e, Hessian %.3e; "
                                          "neighbors whose list lacks the particle: %g",
                      double(r.pair_asymmetry_linear), double(r.pair_asymmetry_hessian), double(r.missing_neighbors));
        emit(line);
        std::snprintf(line, sizeof(line), "4) max |g_cons - (g + psi Z)| / max |g_cons|: linear %.3e, Hessian %.3e",
                      double(r.identity_linear), double(r.identity_hessian));
        emit(line);

        // test 2 on the bump
        const FieldGradients bump = computeGradients(inner_relation, particles, bump_field.name);
        r.conservation_linear_difference = conservationError(volume, bump.linear_direct, "bump, linear difference form");
        r.conservation_linear_conservative = conservationError(volume, bump.linear_conservative, "bump, linear conservative form");
        r.conservation_linear_unmatched = conservationError(volume, bump.linear_unmatched, "bump, linear unmatched form");
        r.conservation_hessian_difference = conservationError(volume, bump.hessian_direct, "bump, Hessian difference form");
        r.conservation_hessian_conservative = conservationError(volume, bump.hessian_conservative, "bump, Hessian conservative form");
        r.conservation_hessian_unmatched = conservationError(volume, bump.hessian_unmatched, "bump, Hessian unmatched form");
        std::snprintf(line, sizeof(line), "2) bump, |sum V g| / sum V |g|:        difference    conservative  reverse weight not matched");
        emit(line);
        std::snprintf(line, sizeof(line), "   linear                       %14.3e %14.3e %14.3e",
                      double(r.conservation_linear_difference), double(r.conservation_linear_conservative),
                      double(r.conservation_linear_unmatched));
        emit(line);
        std::snprintf(line, sizeof(line), "   Hessian                      %14.3e %14.3e %14.3e",
                      double(r.conservation_hessian_difference), double(r.conservation_hessian_conservative),
                      double(r.conservation_hessian_unmatched));
        emit(line);

        // test 3: accuracy in the core
        std::snprintf(line, sizeof(line), "3) RMS error in the core |x| <= %g: %-10s%14s%14s%14s%14s", double(core_radius), "field",
                      form_names[0], form_names[1], form_names[2], form_names[3]);
        emit(line);
        for (int f = 0; f != 4; ++f)
        {
            const FieldGradients g = f == 3 ? smooth : computeGradients(inner_relation, particles, accuracy_fields[f].name);
            StdVec<Vecd> exact(total_particles);
            for (size_t i = 0; i != total_particles; ++i)
                exact[i] = accuracy_fields[f].gradient(position[i]);
            r.error[f][0] = coreRms(position, g.linear_direct, &exact);
            r.error[f][1] = coreRms(position, g.linear_conservative, &exact);
            r.error[f][2] = coreRms(position, g.hessian_direct, &exact);
            r.error[f][3] = coreRms(position, g.hessian_conservative, &exact);
            if (f == 0)
            {
                r.rms_defect_linear = coreRms(position, g.linear_defect, nullptr);
                r.rms_defect_hessian = coreRms(position, g.hessian_defect, nullptr);
                r.rms_h_defect_linear = smoothing_length * r.rms_defect_linear;
                r.rms_h_defect_hessian = smoothing_length * r.rms_defect_hessian;
                r.max_h_defect_linear = smoothing_length * coreMax(position, g.linear_defect);
                r.max_h_defect_hessian = smoothing_length * coreMax(position, g.hessian_defect);
                StdVec<Vecd> r_b(total_particles);
                for (size_t i = 0; i != total_particles; ++i)
                    r_b[i] = -minus_r_b[i];
                r.defect_against_kernel_gradient_integral =
                    normalized(maxDifference(g.linear_defect, r_b), maxNorm(g.linear_defect), "Z_linear vs R_B");
            }
            std::snprintf(line, sizeof(line), "   %-52s%14.3e%14.3e%14.3e%14.3e", accuracy_fields[f].name,
                          double(r.error[f][0]), double(r.error[f][1]), double(r.error[f][2]), double(r.error[f][3]));
            emit(line);
        }
        std::snprintf(line, sizeof(line), "   RMS |Z| in the core: linear %.3e, Hessian %.3e (= the constant-field error of the conservative forms)",
                      double(r.rms_defect_linear), double(r.rms_defect_hessian));
        emit(line);
        std::snprintf(line, sizeof(line), "   h |Z| in the core, max (RMS): linear %.3e (%.3e), Hessian %.3e (%.3e)",
                      double(r.max_h_defect_linear), double(r.rms_h_defect_linear), double(r.max_h_defect_hessian),
                      double(r.rms_h_defect_hessian));
        emit(line);
        std::snprintf(line, sizeof(line), "4) max |Z_linear - R_B| / max |Z_linear|, R_B = -KernelGradientIntegral: %.3e",
                      double(r.defect_against_kernel_gradient_integral));
        emit(line);
    }
    testing::InitGoogleTest(&ac, av);
    return RUN_ALL_TESTS();
}
