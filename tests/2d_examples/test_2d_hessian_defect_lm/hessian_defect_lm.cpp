/**
 * @file 	hessian_defect_lm.cpp
 * @brief 	Position-only optimization of the particle positions that reduces the zero-order defect of the
 * 			Hessian-based gradient, and its effect on the conservative Hessian gradient.
 * @details	The conservative (pairwise antisymmetric) form of the Hessian-based gradient is g^cons_i = g_i + psi_i Z^H_i
 * 			(see test_2d_conservative_hessian_gradient, whose pairwise_gradient.h is used unchanged). Z^H_i is the
 * 			zero-order defect of the Hessian-based weights, it does not depend on the field. On particles of the
 * 			standard (P) relaxation it is not small enough and the conservative form loses the second-order convergence
 * 			of the original form. Here the particles with |x| < 0.6 are moved, with their mass, volume and smoothing
 * 			length unchanged, so that h |Z^H| of the particles in the optimized set S falls below a tolerance.
 *
 * 			Method (Levenberg-Marquardt). Unknowns u: the displacements, in spacings, of the movable particles
 * 			(|x| < 0.6 in the P-relaxed state). Residuals r(u) = h Z^H (two components per particle) of the particles
 * 			of S = {movable particles with |x| <= rho}; the objective is 0.5 |r_S|^2 without a penalty of u. The Jacobian
 * 			is a forward-difference Jacobian (eps = 1e-7). Z^H_i depends on the particles within twice the support radius of
 * 			i (two neighbor hops), so two particles conflict if a row of r_S depends on both. The conflict graph is colored
 * 			greedily and the columns of one color are perturbed together. The step solves the dual form of the damped
 * 			normal equations, (J J^T + lambda I) w = -r_S, du = J^T w, by LDLT. Damping and acceptance after Nielsen.
 * 			A trial step is rejected if the factorization or the solve fails, if the solve is inaccurate
 * 			(|M w + r_S| / |r_S| > 1e-8), if the step is not finite, if the predicted reduction is not positive, if a
 * 			particle would move more than 0.05 spacings, if a movable particle would come closer than 0.75 spacings to any
 * 			other particle (the last two are checked before r is evaluated), if r is not finite, or if the objective does
 * 			not decrease. Before the first step of a stage the colored Jacobian is compared with a dense one, the gain
 * 			ratio is checked for a step of 1e-3 of the first one, and r is recomputed at the same positions; a stage ends
 * 			with one of the statuses of StageStatus. RHO is a list for a continuation (each stage starts from the
 * 			displacements of the stage before; the unknowns are always all movable particles).
 *
 * 			A start that violates the spacing constraint is reported as infeasible (initial_state_feasible = false) and no
 * 			stage is run; this is not a failure of the optimization. The constraint is checked for the pairs that contain a
 * 			movable particle; the smallest distance over all pairs is a separate diagnostic.
 *
 * 			The program runs the P relaxation (5000 steps, as in relaxation_consistency_circle), optimizes, and compares
 * 			the four operators (LinearGradient, SecondOrderGradient and their conservative forms) on the P-relaxed and on the
 * 			optimized particles for nine fields, in the disk |x| <= 0.25 of the P-relaxed state (core), in the optimized
 * 			disk |x| <= 0.6 and in the ring of the fixed particles up to 0.6 + 2 support. The tests check the defect
 * 			reduction, the conservation of the conservative forms, g^cons = g + psi Z, finite values, the spacing and the
 * 			accuracy of the conservative Hessian gradient. They are regression checks for the settings of the ctest.
 *
 * 			Environment variables (all optional): DEFECT_DP (spacing, 0.1), DEFECT_SEED (jitter seed, 1234),
 * 			DEFECT_P_STEPS (5000), DEFECT_RHO (list of rho, "0.25,0.45,0.6"), DEFECT_MAX_ITER (per stage, 400),
 * 			DEFECT_TOL (1e-5, tolerance of max h |Z^H| in S), DEFECT_NN_MIN (0.75), DEFECT_STEP_MAX (0.05),
 * 			DEFECT_EPS (1e-7), DEFECT_STAG (1e-6), DEFECT_EXPECT_INFEASIBLE (1: run only the test of the report of an infeasible
 * 			start, with DEFECT_NN_MIN above the smallest distance), DEFECT_STATE_SAVE=<prefix> (write the P-relaxed state),
 * 			DEFECT_STATE_LOAD=<file> (use a saved P-relaxed state instead of the P relaxation, format as written by
 * 			DEFECT_STATE_SAVE). Output: hessian_defect_lm_dp<dp>_history.csv (one row per accepted step),
 * 			_positions.csv (initial and final positions) and _accuracy.csv (errors of all operators and fields).
 */
#include "../test_2d_conservative_hessian_gradient/pairwise_gradient.h"
#include "sphinxsys.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <iomanip>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
using namespace SPH;
using MatrixXr = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
using VectorXr = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
//----------------------------------------------------------------------
//	Basic parameters.
//----------------------------------------------------------------------
const Real circle_radius = 1.0;
Real particle_spacing = 0.1;
constexpr Real jitter_ratio = 0.25;
unsigned jitter_seed = 1234;
constexpr Real movable_radius = 0.6; // the particles with |x| < movable_radius of the P-relaxed state move
constexpr Real core_radius = 0.25;   // accuracy region (disk of the P-relaxed state)
constexpr int dim = Vecd::SizeAtCompileTime;
using MainExecutionPolicy = execution::ParallelPolicy;
class CircleBody : public ComplexShape
{
  public:
    explicit CircleBody(const std::string &shape_name) : ComplexShape(shape_name)
    {
        add<GeometricShapeBall>(Vecd::Zero(), circle_radius);
    }
};
void applySeededJitter(Vecd *position, size_t total_particles, Real amplitude, unsigned seed)
{
    std::mt19937 generator(seed);
    std::uniform_real_distribution<Real> distribution(-1.0, 1.0);
    for (size_t i = 0; i != total_particles; ++i)
        for (int k = 0; k != position[i].size(); ++k)
            position[i][k] += amplitude * distribution(generator);
}
Real readEnvironmentReal(const char *name, Real default_value, Real lower, Real upper)
{
    const char *text = std::getenv(name);
    if (text == nullptr)
        return default_value;
    char *end = nullptr;
    const double value = std::strtod(text, &end);
    if (end == text || *end != '\0' || !(value >= lower && value <= upper))
    {
        std::cerr << "Invalid value \"" << text << "\" of " << name << ": expected a number in [" << lower << ", "
                  << upper << "]." << std::endl;
        std::exit(EXIT_FAILURE);
    }
    return Real(value);
}
std::string readEnvironmentString(const char *name, const std::string &default_value = std::string())
{
    const char *text = std::getenv(name);
    return text == nullptr ? default_value : std::string(text);
}
//----------------------------------------------------------------------
//	State files: the positions of the P-relaxed state, text, 17 digits. The file also holds the jittered positions,
//	which identify the particle order and the generator parameters, and Z^H of the state, which the reloaded state
//	has to reproduce.
//----------------------------------------------------------------------
[[noreturn]] void stateError(const std::string &path, const std::string &message)
{
    std::cerr << "State file " << path << ": " << message << std::endl;
    std::exit(EXIT_FAILURE);
}
std::string stateFileName(const std::string &prefix)
{
    char suffix[64];
    std::snprintf(suffix, sizeof(suffix), "_P_dp%g.state", double(particle_spacing));
    return prefix + suffix;
}
void writeState(const std::string &path, const Vecd *jittered, const Vecd *position, const Vecd *z_hessian, size_t count,
                Real smoothing_length)
{
    std::ofstream file(path);
    if (!file)
        stateError(path, "cannot be opened for writing");
    file << std::setprecision(17);
    file << "type P\ndimension " << dim << "\nreal_bytes " << sizeof(Real) << "\nparticles " << count << "\nspacing "
         << particle_spacing << "\nsmoothing_length " << smoothing_length << "\ncircle_radius " << circle_radius
         << "\njitter_ratio " << jitter_ratio << "\njitter_seed " << jitter_seed << "\ncolumns jittered,position,ZH\n";
    for (size_t i = 0; i != count; ++i)
    {
        for (const Vecd *array : {jittered, position, z_hessian})
            for (int k = 0; k != dim; ++k)
                file << array[i][k] << " ";
        file << "\n";
    }
    file.flush();
    if (!file)
        stateError(path, "writing failed");
}
// Exits with a message if the file does not belong to this run (type, dimension, precision, particle count, spacing,
// smoothing length, geometry, jitter, particle order).
void readState(const std::string &path, const Vecd *jittered, size_t count, Real smoothing_length,
               StdVec<Vecd> &position, StdVec<Vecd> &z_hessian)
{
    std::ifstream file(path);
    if (!file)
        stateError(path, "cannot be opened");
    auto readValue = [&](const char *key)
    {
        std::string name, value;
        if (!(file >> name >> value) || name != key)
            stateError(path, std::string("the header entry \"") + key + "\" is missing or out of order");
        return value;
    };
    auto toReal = [&](const std::string &text, const char *key)
    {
        char *end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        if (end == text.c_str() || *end != '\0' || !std::isfinite(value))
            stateError(path, std::string("the value of \"") + key + "\" is not a finite number");
        return value;
    };
    auto agrees = [](double a, double b) { return std::abs(a - b) <= 1.0e-14 * std::abs(b); };
    if (readValue("type") != "P")
        stateError(path, "the state type is not P");
    if (toReal(readValue("dimension"), "dimension") != double(dim))
        stateError(path, "the space dimension differs");
    if (toReal(readValue("real_bytes"), "real_bytes") != double(sizeof(Real)))
        stateError(path, "the floating point type differs");
    if (toReal(readValue("particles"), "particles") != double(count))
        stateError(path, "the particle count differs from " + std::to_string(count) + " of this run");
    if (!agrees(toReal(readValue("spacing"), "spacing"), particle_spacing))
        stateError(path, "the particle spacing differs");
    if (!agrees(toReal(readValue("smoothing_length"), "smoothing_length"), smoothing_length))
        stateError(path, "the smoothing length differs");
    if (!agrees(toReal(readValue("circle_radius"), "circle_radius"), circle_radius))
        stateError(path, "the circle radius differs");
    if (!agrees(toReal(readValue("jitter_ratio"), "jitter_ratio"), jitter_ratio))
        stateError(path, "the jitter ratio differs");
    if (toReal(readValue("jitter_seed"), "jitter_seed") != double(jitter_seed))
        stateError(path, "the jitter seed differs");
    readValue("columns");
    position.resize(count);
    z_hessian.resize(count);
    for (size_t i = 0; i != count; ++i)
    {
        Vecd jittered_in_file;
        for (Vecd *array : {&jittered_in_file, &position[i], &z_hessian[i]})
            for (int k = 0; k != dim; ++k)
            {
                double value = 0.0;
                if (!(file >> value) || !std::isfinite(value))
                    stateError(path, "a value of particle " + std::to_string(i) + " is missing or not finite");
                (*array)[k] = value;
            }
        if ((jittered_in_file - jittered[i]).norm() > 1.0e-9 * particle_spacing)
            stateError(path, "the particle order or the jitter differs from this run");
    }
    file >> std::ws;
    if (file.peek() != std::ifstream::traits_type::eof())
        stateError(path, "there is data after the last particle");
}
//----------------------------------------------------------------------
//	Test fields. The first nine are used by the accuracy study, the compact bump only for the conservation check.
//----------------------------------------------------------------------
struct TestField
{
    const char *variable;
    const char *label;
    Real (*value)(const Vecd &);
    Vecd (*gradient)(const Vecd &);
};
constexpr Real bump_radius = 0.8;
Real fieldOne(const Vecd &) { return 1.0; }
Vecd gradientOne(const Vecd &) { return Vecd::Zero(); }
Real fieldX(const Vecd &x) { return x[0]; }
Vecd gradientX(const Vecd &) { return Vecd(1.0, 0.0); }
Real fieldY(const Vecd &x) { return x[1]; }
Vecd gradientY(const Vecd &) { return Vecd(0.0, 1.0); }
Real fieldXX(const Vecd &x) { return x[0] * x[0]; }
Vecd gradientXX(const Vecd &x) { return Vecd(2.0 * x[0], 0.0); }
Real fieldYY(const Vecd &x) { return x[1] * x[1]; }
Vecd gradientYY(const Vecd &x) { return Vecd(0.0, 2.0 * x[1]); }
Real fieldXY(const Vecd &x) { return x[0] * x[1]; }
Vecd gradientXY(const Vecd &x) { return Vecd(x[1], x[0]); }
Real fieldMixed(const Vecd &x) { return 0.3 * x[0] - 0.7 * x[1] + 0.5 * x[0] * x[0] - 0.4 * x[1] * x[1] + 0.8 * x[0] * x[1]; }
Vecd gradientMixed(const Vecd &x) { return Vecd(0.3 + x[0] + 0.8 * x[1], -0.7 - 0.8 * x[1] + 0.8 * x[0]); }
// psi_1 = sin(3x) cos(2y)
Real fieldSmooth(const Vecd &x) { return std::sin(3.0 * x[0]) * std::cos(2.0 * x[1]); }
Vecd gradientSmooth(const Vecd &x)
{
    return Vecd(3.0 * std::cos(3.0 * x[0]) * std::cos(2.0 * x[1]), -2.0 * std::sin(3.0 * x[0]) * std::sin(2.0 * x[1]));
}
// psi_2 = exp(-3 ((x - 0.2)^2 + (y + 0.1)^2))
Real fieldGauss(const Vecd &x)
{
    const Real u = x[0] - 0.2, v = x[1] + 0.1;
    return std::exp(-3.0 * (u * u + v * v));
}
Vecd gradientGauss(const Vecd &x)
{
    const Real u = x[0] - 0.2, v = x[1] + 0.1;
    return Vecd(-6.0 * u * fieldGauss(x), -6.0 * v * fieldGauss(x));
}
Real fieldBump(const Vecd &x)
{
    const Real q = x.squaredNorm() / (bump_radius * bump_radius);
    return q < 1.0 ? std::pow(1.0 - q, 4) : 0.0;
}
Vecd gradientBump(const Vecd &x)
{
    const Real q = x.squaredNorm() / (bump_radius * bump_radius);
    return q < 1.0 ? Vecd(-8.0 * std::pow(1.0 - q, 3) / (bump_radius * bump_radius) * x) : Vecd(Vecd::Zero());
}
constexpr int number_of_fields = 9;
constexpr int field_constant = 0, field_smooth = 7, field_gauss = 8; // the constant field gives Z, the last two the accuracy
const TestField test_fields[number_of_fields] = {
    {"Constant", "1", fieldOne, gradientOne},
    {"GfX", "x", fieldX, gradientX},
    {"GfY", "y", fieldY, gradientY},
    {"GfXX", "x^2", fieldXX, gradientXX},
    {"GfYY", "y^2", fieldYY, gradientYY},
    {"GfXY", "x y", fieldXY, gradientXY},
    {"GfMixed", "mixed quadratic", fieldMixed, gradientMixed},
    {"GfSmooth", "sin(3x)cos(2y)", fieldSmooth, gradientSmooth},
    {"GfGauss", "exp(-3((x-0.2)^2+(y+0.1)^2))", fieldGauss, gradientGauss}};
const TestField test_bump = {"GfBump", "compact bump", fieldBump, gradientBump};
constexpr int number_of_operators = 4; // the order of the arrays below
const char *operator_labels[number_of_operators] = {"lin", "lin-c", "hes", "hes-c"};
enum OperatorIndex
{
    op_linear = 0, op_linear_conservative, op_hessian, op_hessian_conservative
};
constexpr int number_of_regions = 3;
const char *region_labels[number_of_regions] = {"core (r<=0.25)", "optimized disk (r<=0.6)", "ring (0.6<r<=0.6+2 support)"};
//----------------------------------------------------------------------
//	Statistics. A value which is not finite is flagged and not added.
//----------------------------------------------------------------------
struct Statistics
{
    size_t count = 0;
    Real sum_square = 0.0;
    Real max_value = 0.0;
    bool not_finite = false;
    void add(Real value)
    {
        if (!std::isfinite(value))
        {
            not_finite = true;
            return;
        }
        ++count;
        sum_square += value * value;
        max_value = SMAX(max_value, value);
    }
    Real rms() const { return count == 0 ? Real(0.0) : Real(std::sqrt(sum_square / Real(count))); }
};
//----------------------------------------------------------------------
//	The zero-order defect Z^H of the Hessian-based weights at the current positions: the dynamics of the
//	conservative Hessian gradient test in the order of its measure(). updateLinearWeights() adds the weights of
//	the linear form, which only the gradient study needs.
//----------------------------------------------------------------------
class DefectEvaluation
{
  public:
    DefectEvaluation(RealBody &body, Inner<> &inner)
        : cell_linked_list_(body), update_relation_(inner), linear_correction_matrix_(DynamicsArgs(inner, 0.0)),
          displacement_matrix_gradient_(inner), hessian_correction_matrix_(DynamicsArgs(inner, 0.0)),
          linear_weights_(inner, "Linear", false), hessian_weights_(inner, "Hessian", true),
          hessian_defect_(inner, "Constant", "Hessian"){};
    void update()
    {
        cell_linked_list_.exec();
        update_relation_.exec();
        linear_correction_matrix_.exec();
        displacement_matrix_gradient_.exec();
        hessian_correction_matrix_.exec();
        hessian_weights_.exec();
        hessian_defect_.exec();
    }
    void updateLinearWeights() { linear_weights_.exec(); }

  private:
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> cell_linked_list_;
    UpdateRelation<MainExecutionPolicy, Inner<>> update_relation_;
    InteractionDynamicsCK<MainExecutionPolicy, LinearCorrectionMatrix<Inner<WithUpdate>>> linear_correction_matrix_;
    InteractionDynamicsCK<MainExecutionPolicy, DisplacementMatrixGradient<Inner<>>> displacement_matrix_gradient_;
    InteractionDynamicsCK<MainExecutionPolicy, HessianCorrectionMatrix<Inner<WithUpdate>>> hessian_correction_matrix_;
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseWeightMatrices<Inner<>>> linear_weights_;
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseWeightMatrices<Inner<>>> hessian_weights_;
    InteractionDynamicsCK<MainExecutionPolicy, PairwiseGradient<Inner<>>> hessian_defect_;
};
//----------------------------------------------------------------------
//	The gradients of the four operators for one field, copied right after each operator (LinearGradient and
//	SecondOrderGradient write the same variable). The correction matrices and the weights must be up to date.
//----------------------------------------------------------------------
struct FieldGradients
{
    StdVec<Vecd> linear_direct, linear_closed, linear_conservative, linear_defect;
    StdVec<Vecd> hessian_direct, hessian_closed, hessian_conservative, hessian_defect;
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
// a value which is not finite makes the result NaN (SMAX would drop a NaN as soon as a finite value follows)
Real maxOfVariable(BaseParticles &particles, const std::string &name, size_t total_particles)
{
    const Real *data = particles.getVariableDataByName<Real>(name);
    Real value = 0.0;
    for (size_t i = 0; i != total_particles; ++i)
    {
        if (!std::isfinite(data[i]))
            return std::numeric_limits<Real>::quiet_NaN();
        value = SMAX(value, data[i]);
    }
    return value;
}
Real sumOfVariable(BaseParticles &particles, const std::string &name, size_t total_particles)
{
    const Real *data = particles.getVariableDataByName<Real>(name);
    Real value = 0.0;
    for (size_t i = 0; i != total_particles; ++i)
        value += data[i];
    return value;
}
FieldGradients computeGradients(Inner<> &inner_relation, BaseParticles &particles, const std::string &name)
{
    InteractionDynamicsCK<MainExecutionPolicy, LinearGradient<Inner<Real>>> linear_gradient(DynamicsArgs(inner_relation, name));
    InteractionDynamicsCK<MainExecutionPolicy, Hessian<Inner<Real>>> hessian(DynamicsArgs(inner_relation, name));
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
    g.linear_defect = copyParticleVariable<Vecd>(particles, name + "LinearDefect", total_particles);
    g.linear_pair_asymmetry = maxOfVariable(particles, name + "LinearPairAsymmetry", total_particles);
    g.linear_pair_flux = maxOfVariable(particles, name + "LinearPairFlux", total_particles);
    g.missing_neighbors = sumOfVariable(particles, name + "LinearMissingNeighbor", total_particles);
    hessian_pairwise.exec();
    g.hessian_closed = copyParticleVariable<Vecd>(particles, name + "HessianClosed", total_particles);
    g.hessian_conservative = copyParticleVariable<Vecd>(particles, name + "HessianConservative", total_particles);
    g.hessian_defect = copyParticleVariable<Vecd>(particles, name + "HessianDefect", total_particles);
    g.hessian_pair_asymmetry = maxOfVariable(particles, name + "HessianPairAsymmetry", total_particles);
    g.hessian_pair_flux = maxOfVariable(particles, name + "HessianPairFlux", total_particles);
    g.missing_neighbors += sumOfVariable(particles, name + "HessianMissingNeighbor", total_particles);
    return g;
}
//----------------------------------------------------------------------
//	The movable particles and the residual r(u) = h Z^H of the movable particles for displacements u (in spacings)
//	from the start positions. The two spacing functions are the constraint of the optimization (pairs with a
//	movable particle) and a diagnostic of the whole particle set.
//----------------------------------------------------------------------
using Clock = std::chrono::steady_clock;
class MovableParticles
{
  public:
    MovableParticles(BaseParticles &particles, DefectEvaluation &evaluation, Real smoothing_length, Real support_radius)
        : evaluation_(evaluation), position_(particles.getVariableDataByName<Vecd>("Position")),
          z_hessian_(particles.getVariableDataByName<Vecd>("ConstantHessianDefect")), total_(particles.TotalRealParticles()),
          smoothing_length_(smoothing_length), support_radius_(support_radius),
          start_(position_, position_ + total_)
    {
        for (size_t i = 0; i != total_; ++i)
            if (start_[i].norm() < movable_radius)
                movable_.push_back(i);
    }
    size_t size() const { return movable_.size(); }
    Eigen::Index dofs() const { return Eigen::Index(movable_.size()) * dim; }
    size_t index(size_t p) const { return movable_[p]; }
    Real startDistance(size_t p) const { return start_[movable_[p]].norm(); }
    // distance of two movable particles at the current positions, in spacings
    Real distance(size_t q, size_t p) const { return (position_[movable_[q]] - position_[movable_[p]]).norm() / particle_spacing; }
    Real supportRadius() const { return support_radius_; }
    long evaluations() const { return evaluations_; }
    double seconds() const { return seconds_; }
    void setPositions(const VectorXr &u)
    {
        for (size_t p = 0; p != movable_.size(); ++p)
        {
            Vecd x = start_[movable_[p]];
            for (int c = 0; c != dim; ++c)
                x[c] += particle_spacing * u[Eigen::Index(p) * dim + c];
            position_[movable_[p]] = x;
        }
    }
    // false if a component of r is not finite
    bool residual(const VectorXr &u, VectorXr &r)
    {
        const auto begin = Clock::now();
        setPositions(u);
        evaluation_.update();
        r.resize(dofs());
        for (size_t p = 0; p != movable_.size(); ++p)
            for (int c = 0; c != dim; ++c)
                r[Eigen::Index(p) * dim + c] = smoothing_length_ * z_hessian_[movable_[p]][c];
        ++evaluations_;
        seconds_ += std::chrono::duration<double>(Clock::now() - begin).count();
        return r.allFinite();
    }
    // smallest distance, in spacings, between a movable particle and any other particle
    Real movableSpacing() const
    {
        Real nearest = MaxReal;
        for (size_t index_i : movable_)
            for (size_t j = 0; j != total_; ++j)
                if (j != index_i)
                    nearest = SMIN(nearest, Real((position_[index_i] - position_[j]).squaredNorm()));
        return std::sqrt(nearest) / particle_spacing;
    }
    // smallest distance, in spacings, between any two particles (diagnostic)
    Real globalSpacing() const
    {
        Real nearest = MaxReal;
        for (size_t i = 0; i != total_; ++i)
            for (size_t j = i + 1; j != total_; ++j)
                nearest = SMIN(nearest, Real((position_[i] - position_[j]).squaredNorm()));
        return std::sqrt(nearest) / particle_spacing;
    }

  private:
    DefectEvaluation &evaluation_;
    Vecd *position_;
    const Vecd *z_hessian_;
    size_t total_;
    Real smoothing_length_, support_radius_;
    StdVec<Vecd> start_;
    StdVec<size_t> movable_;
    long evaluations_ = 0;
    double seconds_ = 0.0;
};
//----------------------------------------------------------------------
//	Levenberg-Marquardt. Constants which are not settings: the window of the stagnation heuristic, the initial
//	damping (relative to the largest diagonal of J J^T), the limit of the damping, the accuracy of the linear solve
//	and of the restoration of r, and the thresholds of the checks before the first step of a stage.
//----------------------------------------------------------------------
struct LmSettings
{
    StdVec<Real> stages{0.25, 0.45, 0.6};
    Real eps = 1.0e-7, step_max = 0.05, nearest_limit = 0.75, tolerance = 1.0e-5, stagnation = 1.0e-6;
    int max_iterations = 400;
    static constexpr int stagnation_window = 10;
    static constexpr Real lambda_initial_factor = 1.0e-3, lambda_limit = 1.0e12;
    static constexpr Real linear_residual_limit = 1.0e-8, restore_limit = 1.0e-10;
    // r recomputed at the accepted positions must agree with r to restore_limit * max(max |r|, restore_scale). The round-off of
    // h Z^H is about 1e-15 whatever the size of r, so a limit relative to max |r| alone would reject a correctly restored state
    // once |r| is of the size of the tolerance (relative errors of 7e-11 to 9e-11 were seen there, 1e-15 in absolute terms).
    static constexpr Real restore_scale = 1.0e-2;
    static constexpr Real jacobian_check_limit = 1.0e-6, gain_check_limit = 1.0e-2;
};
enum class StageStatus
{
    converged,
    max_iterations,
    stagnation_heuristic,
    damping_limit,
    restore_check_failed,
    jacobian_check_failed,
    gain_ratio_check_failed,
    non_finite_residual,
    empty_region
};
const char *statusName(StageStatus status)
{
    switch (status)
    {
    case StageStatus::converged: return "converged";
    case StageStatus::max_iterations: return "max_iterations";
    case StageStatus::stagnation_heuristic: return "stagnation_heuristic";
    case StageStatus::damping_limit: return "damping_limit";
    case StageStatus::restore_check_failed: return "restore_check_failed";
    case StageStatus::jacobian_check_failed: return "jacobian_check_failed";
    case StageStatus::gain_ratio_check_failed: return "gain_ratio_check_failed";
    case StageStatus::non_finite_residual: return "non_finite_residual";
    default: return "empty_region";
    }
}
struct StageReport
{
    Real rho = 0.0;
    size_t particles_in_s = 0;
    StageStatus status = StageStatus::converged;
    int iterations = 0, colours = 0;
    long evaluations = 0;
    double seconds = 0.0;
    Real max_start = 0.0, max_end = 0.0, rms_start = 0.0, rms_end = 0.0; // h |Z^H| in S
    Real jacobian_check = std::nan(""), gain_check = std::nan("");
    Real lambda_first = 0.0, lambda_smallest = 0.0, lambda_largest = 0.0, gain_smallest = 0.0, gain_largest = 0.0;
    Real largest_linear_residual = 0.0, largest_restore_error = 0.0, final_restore_error = 0.0;
    std::map<std::string, int> rejections;
};
struct LmReport
{
    bool initial_state_feasible = true;
    Real initial_movable_spacing = std::nan(""), initial_global_spacing = std::nan("");
    StdVec<StageReport> stages;
    VectorXr u;
    Real max_movable_start = 0.0, max_movable_end = 0.0, rms_movable_start = 0.0, rms_movable_end = 0.0; // h |Z^H|, all movable
    Real final_movable_spacing = std::nan("");
    long evaluations = 0, verification_evaluations = 0;
    double seconds = 0.0;
    bool optimized() const // every requested stage ran and converged
    {
        return initial_state_feasible && !stages.empty() && stages.back().status == StageStatus::converged;
    }
};
// largest and RMS norm of the two-component blocks of v for the particles of the list
void blockStatistics(const VectorXr &v, const StdVec<size_t> &particles, Real &largest, Real &rms)
{
    Real sum_square = 0.0;
    largest = 0.0;
    for (size_t p : particles)
    {
        const Real norm = v.segment<dim>(Eigen::Index(p) * dim).norm();
        if (!std::isfinite(norm))
        {
            largest = rms = std::nan("");
            return;
        }
        largest = SMAX(largest, norm);
        sum_square += norm * norm;
    }
    rms = particles.empty() ? Real(0.0) : Real(std::sqrt(sum_square / Real(particles.size())));
}
// Sparsity of the Jacobian rows of S and coloring of its columns. rows_of[p] holds the row particles within the given
// radius (the dependency radius of Z^H plus a margin, in spacings) of column particle p. Two column particles conflict
// if they share a row. The conflict graph is colored greedily, highest degree first.
struct Pattern
{
    StdVec<StdVec<int>> rows_of; // for each column particle the row particles within the radius
    StdVec<int> colour;
    int colours = 0;
};
Pattern buildPattern(const MovableParticles &movable, const StdVec<int> &row_of, Real radius)
{
    const size_t m = movable.size();
    Pattern pattern;
    pattern.rows_of.resize(m);
    pattern.colour.assign(m, -1);
    StdVec<StdVec<int>> columns_of(m);
    for (size_t q = 0; q != m; ++q)
        if (row_of[q] >= 0)
            for (size_t p = 0; p != m; ++p)
                if (movable.distance(q, p) <= radius)
                {
                    pattern.rows_of[p].push_back(int(q));
                    columns_of[q].push_back(int(p));
                }
    StdVec<StdVec<char>> conflict(m, StdVec<char>(m, 0));
    for (size_t q = 0; q != m; ++q)
        for (int a : columns_of[q])
            for (int b : columns_of[q])
                conflict[a][b] = 1;
    StdVec<int> order, degree(m, 0);
    for (size_t p = 0; p != m; ++p)
        if (!pattern.rows_of[p].empty())
        {
            order.push_back(int(p));
            for (size_t b = 0; b != m; ++b)
                degree[p] += (b != p && conflict[p][b]) ? 1 : 0;
        }
    std::sort(order.begin(), order.end(), [&](int a, int b) { return degree[a] != degree[b] ? degree[a] > degree[b] : a < b; });
    for (int p : order)
    {
        StdVec<char> used(pattern.colours + 1, 0);
        for (size_t b = 0; b != m; ++b)
            if (int(b) != p && conflict[p][b] && pattern.colour[b] >= 0)
                used[pattern.colour[b]] = 1;
        int colour = 0;
        while (used[colour])
            ++colour;
        pattern.colour[p] = colour;
        pattern.colours = std::max(pattern.colours, colour + 1);
    }
    return pattern;
}
// Forward differences (r(u + eps e) - r0) / eps of the rows of S. Colored: one color and one coordinate per evaluation.
// Dense: one column per evaluation (the check of the colored one). False if an evaluation is not finite.
bool coloredForward(MovableParticles &movable, const VectorXr &base, const VectorXr &r0, Real eps, const Pattern &pattern,
                    const StdVec<int> &row_of, Eigen::Index n_rows, MatrixXr &jacobian)
{
    const size_t m = movable.size();
    jacobian = MatrixXr::Zero(n_rows, movable.dofs());
    StdVec<StdVec<int>> members(pattern.colours);
    for (size_t p = 0; p != m; ++p)
        if (pattern.colour[p] >= 0)
            members[pattern.colour[p]].push_back(int(p));
    for (const StdVec<int> &group : members)
        for (int c = 0; c != dim; ++c)
        {
            VectorXr u = base, r;
            for (int p : group)
                u[Eigen::Index(p) * dim + c] += eps;
            if (!movable.residual(u, r))
                return false;
            for (int p : group)
                for (int q : pattern.rows_of[p])
                    for (int d = 0; d != dim; ++d)
                        jacobian(Eigen::Index(row_of[q]) * dim + d, Eigen::Index(p) * dim + c) =
                            (r[Eigen::Index(q) * dim + d] - r0[Eigen::Index(q) * dim + d]) / eps;
        }
    return true;
}
bool denseForward(MovableParticles &movable, const VectorXr &base, const VectorXr &r0, Real eps, const StdVec<int> &row_of,
                  Eigen::Index n_rows, MatrixXr &jacobian)
{
    const size_t m = movable.size();
    jacobian = MatrixXr::Zero(n_rows, movable.dofs());
    for (Eigen::Index k = 0; k != movable.dofs(); ++k)
    {
        VectorXr u = base, r;
        u[k] += eps;
        if (!movable.residual(u, r))
            return false;
        for (size_t q = 0; q != m; ++q)
            if (row_of[q] >= 0)
                for (int d = 0; d != dim; ++d)
                    jacobian(Eigen::Index(row_of[q]) * dim + d, k) = (r[Eigen::Index(q) * dim + d] - r0[Eigen::Index(q) * dim + d]) / eps;
    }
    return true;
}
LmReport runLevenbergMarquardt(MovableParticles &movable, const LmSettings &settings, std::ostream &history)
{
    LmReport report;
    const size_t m = movable.size();
    const Eigen::Index n_dof = movable.dofs();
    const Real exact_radius = 2.0 * movable.supportRadius() / particle_spacing; // dependency radius of Z^H_i in spacings
    StdVec<size_t> all_movable(m);
    for (size_t p = 0; p != m; ++p)
        all_movable[p] = p;
    report.u = VectorXr::Zero(n_dof);
    VectorXr &u = report.u;
    VectorXr r;
    //	The start must satisfy the constraint, and its residual must be finite: otherwise there is nothing to optimize
    //	and this is reported as such, not as a failure of the optimization.
    movable.setPositions(u);
    report.initial_movable_spacing = movable.movableSpacing();
    report.initial_global_spacing = movable.globalSpacing();
    report.final_movable_spacing = report.initial_movable_spacing;
    if (!(report.initial_movable_spacing >= settings.nearest_limit))
    {
        report.initial_state_feasible = false;
        std::printf("[lm] the start violates the spacing constraint: smallest distance of a movable particle %.4f dp < %.4f dp. "
                    "This is not an optimization failure, nothing was run.\n",
                    double(report.initial_movable_spacing), double(settings.nearest_limit));
        return report;
    }
    const long evaluations_at_begin = movable.evaluations();
    const double seconds_at_begin = movable.seconds();
    long verification_evaluations = 0;
    double verification_seconds = 0.0;
    auto verification = [&](const auto &work)
    {
        const auto begin = Clock::now();
        const long before = movable.evaluations();
        work();
        verification_seconds += std::chrono::duration<double>(Clock::now() - begin).count();
        verification_evaluations += movable.evaluations() - before;
    };
    if (!movable.residual(u, r))
    {
        StageReport stage;
        stage.status = StageStatus::non_finite_residual;
        report.stages.push_back(stage);
        std::printf("[lm] h Z^H of the start is not finite.\n");
        return report;
    }
    blockStatistics(r, all_movable, report.max_movable_start, report.rms_movable_start);
    report.max_movable_end = report.max_movable_start;
    report.rms_movable_end = report.rms_movable_start;
    history << "stage,rho,iteration,evaluations,seconds,cost,max_hZH_S,rms_hZH_S,max_hZH_movable,rms_hZH_movable,lambda,gain,rejected_trials,"
               "step_max_dp,nearest_movable_dp\n";
    history << std::setprecision(10);

    for (size_t stage_index = 0; stage_index != settings.stages.size(); ++stage_index)
    {
        StageReport stage;
        stage.rho = settings.stages[stage_index];
        //	S = the movable particles with |x| <= rho of the P-relaxed state: the rows of the objective and the set of
        //	the stopping criterion.
        StdVec<int> row_of(m, -1);
        StdVec<size_t> s_particles;
        for (size_t p = 0; p != m; ++p)
            if (movable.startDistance(p) <= stage.rho)
            {
                row_of[p] = int(s_particles.size());
                s_particles.push_back(p);
            }
        stage.particles_in_s = s_particles.size();
        if (s_particles.empty())
        {
            stage.status = StageStatus::empty_region;
            report.stages.push_back(stage);
            std::printf("[lm] stage %zu: rho = %.2f contains no movable particle.\n", stage_index + 1, double(stage.rho));
            break;
        }
        const Eigen::Index n_rows = Eigen::Index(s_particles.size()) * dim;
        auto restrictToS = [&](const VectorXr &full)
        {
            VectorXr part(n_rows);
            for (size_t k = 0; k != s_particles.size(); ++k)
                part.segment<dim>(Eigen::Index(k) * dim) = full.segment<dim>(Eigen::Index(s_particles[k]) * dim);
            return part;
        };
        const long evaluations_at_stage = movable.evaluations() - verification_evaluations - evaluations_at_begin; // solver only
        const double seconds_at_stage = movable.seconds() - verification_seconds - seconds_at_begin;
        VectorXr r_s = restrictToS(r);
        Real cost = 0.5 * r_s.squaredNorm();
        blockStatistics(r, s_particles, stage.max_start, stage.rms_start);
        Real max_s = stage.max_start, rms_s = stage.rms_start;
        std::printf("[lm] stage %zu of %zu: rho=%.2f (%zu particles in S, %ld unknowns), tolerance max h|Z^H| in S %.1e, max %d iterations\n",
                    stage_index + 1, settings.stages.size(), double(stage.rho), s_particles.size(), long(n_dof), double(settings.tolerance),
                    settings.max_iterations);

        Real lambda = -1.0, nu = 2.0, used_lambda = 0.0, used_gain = std::nan(""), used_step_max = 0.0;
        Real used_nearest = movable.movableSpacing();
        int used_rejected = 0, iteration = 0;
        stage.lambda_smallest = stage.gain_smallest = MaxReal;
        stage.gain_largest = -MaxReal;
        StdVec<Real> cost_history{cost};
        MatrixXr J;
        auto checkRestore = [&]()
        {
            VectorXr r_again;
            const bool finite = movable.residual(u, r_again);
            const Real error = finite ? Real((r_again - r).cwiseAbs().maxCoeff() / SMAX(Real(r.cwiseAbs().maxCoeff()), LmSettings::restore_scale))
                                      : std::numeric_limits<Real>::infinity();
            stage.largest_restore_error = SMAX(stage.largest_restore_error, error);
            return error;
        };
        auto writeHistory = [&]()
        {
            Real max_all, rms_all;
            blockStatistics(r, all_movable, max_all, rms_all);
            history << stage_index + 1 << "," << stage.rho << "," << iteration << "," << movable.evaluations() - verification_evaluations - evaluations_at_begin
                    << "," << movable.seconds() - verification_seconds - seconds_at_begin << "," << cost << "," << max_s << "," << rms_s << ","
                    << max_all << "," << rms_all << "," << used_lambda << "," << used_gain << "," << used_rejected << "," << used_step_max << ","
                    << used_nearest << "\n";
        };
        for (;;)
        {
            writeHistory();
            const bool converged = max_s <= settings.tolerance;
            const bool stagnated = int(cost_history.size()) > LmSettings::stagnation_window &&
                                   cost_history[cost_history.size() - 1 - LmSettings::stagnation_window] - cost <
                                       settings.stagnation * cost_history[cost_history.size() - 1 - LmSettings::stagnation_window];
            if (converged || iteration >= settings.max_iterations || stagnated)
            {
                stage.status = converged ? StageStatus::converged : iteration >= settings.max_iterations ? StageStatus::max_iterations : StageStatus::stagnation_heuristic;
                break;
            }
            //	Jacobian of the rows of S at the accepted u
            movable.setPositions(u);
            const Pattern pattern = buildPattern(movable, row_of, exact_radius + 2.0 * settings.eps + 1.0e-3);
            stage.colours = pattern.colours;
            if (!coloredForward(movable, u, r, settings.eps, pattern, row_of, n_rows, J))
            {
                stage.status = StageStatus::non_finite_residual;
                break;
            }
            const VectorXr gradient = J.transpose() * r_s;
            const MatrixXr A = J * J.transpose();
            if (iteration == 0)
            {
                //	Checks of the linear model before the first step of the stage: colored against dense Jacobian, the gain ratio of a
                //	step of 1e-3 of the first Levenberg-Marquardt step, and r recomputed at the same positions.
                bool valid = true, finite = true;
                verification(
                    [&]
                    {
                        MatrixXr J_dense;
                        if (!denseForward(movable, u, r, settings.eps, row_of, n_rows, J_dense))
                        {
                            finite = false;
                            return;
                        }
                        stage.jacobian_check = (J - J_dense).cwiseAbs().maxCoeff() / J_dense.cwiseAbs().maxCoeff();
                        MatrixXr M = A;
                        M.diagonal().array() += LmSettings::lambda_initial_factor * A.diagonal().maxCoeff();
                        const VectorXr d = 1.0e-3 * (J.transpose() * M.ldlt().solve(-r_s));
                        const Real predicted = -(gradient.dot(d) + 0.5 * (J * d).squaredNorm());
                        VectorXr r_trial;
                        if (!movable.residual(u + d, r_trial))
                        {
                            finite = false;
                            return;
                        }
                        const Real actual = 0.5 * (r_s.squaredNorm() - restrictToS(r_trial).squaredNorm());
                        stage.gain_check = std::abs(actual / predicted - 1.0);
                        valid = stage.jacobian_check <= LmSettings::jacobian_check_limit && stage.gain_check <= LmSettings::gain_check_limit;
                    });
                std::printf("[lm]   checks: colored against dense Jacobian %.2e (limit %.0e), gain ratio of 1e-3 x first step differs from 1 by %.2e (limit %.0e), colours %d\n",
                            double(stage.jacobian_check), double(LmSettings::jacobian_check_limit), double(stage.gain_check),
                            double(LmSettings::gain_check_limit), stage.colours);
                if (!finite)
                {
                    stage.status = StageStatus::non_finite_residual;
                    break;
                }
                if (!valid)
                {
                    stage.status = (stage.jacobian_check <= LmSettings::jacobian_check_limit) ? StageStatus::gain_ratio_check_failed : StageStatus::jacobian_check_failed;
                    break;
                }
                verification([&] { checkRestore(); });
            }
            if (lambda < 0.0)
                lambda = stage.lambda_first = LmSettings::lambda_initial_factor * A.diagonal().maxCoeff();
            bool accepted = false;
            int trial = 0;
            while (!accepted)
            {
                if (!(lambda <= LmSettings::lambda_limit))
                {
                    stage.status = StageStatus::damping_limit;
                    break;
                }
                ++trial;
                auto reject = [&](const char *reason)
                {
                    ++stage.rejections[reason];
                    stage.lambda_largest = SMAX(stage.lambda_largest, lambda);
                    lambda *= nu;
                    nu *= 2.0;
                };
                MatrixXr M = A;
                M.diagonal().array() += lambda;
                const Eigen::LDLT<MatrixXr> ldlt(M);
                if (ldlt.info() != Eigen::Success || !ldlt.isPositive())
                {
                    reject("ldlt_decomposition_failed");
                    continue;
                }
                const VectorXr w = ldlt.solve(-r_s);
                if (ldlt.info() != Eigen::Success || !w.allFinite())
                {
                    reject("ldlt_solve_failed");
                    continue;
                }
                const Real linear_residual = (M * w + r_s).norm() / r_s.norm();
                if (!(linear_residual <= LmSettings::linear_residual_limit))
                {
                    reject("linear_residual_too_large");
                    continue;
                }
                const VectorXr delta = J.transpose() * w;
                if (!delta.allFinite())
                {
                    reject("step_not_finite");
                    continue;
                }
                const Real predicted = -(gradient.dot(delta) + 0.5 * (J * delta).squaredNorm());
                if (!(predicted > 0.0) || !std::isfinite(predicted))
                {
                    reject("predicted_reduction_not_positive");
                    continue;
                }
                Real step_max = 0.0, step_rms = 0.0;
                blockStatistics(delta, all_movable, step_max, step_rms);
                if (!(step_max <= settings.step_max))
                {
                    reject("step_above_max");
                    continue;
                }
                const VectorXr u_trial = u + delta;
                movable.setPositions(u_trial);
                const Real trial_nearest = movable.movableSpacing();
                if (!(trial_nearest >= settings.nearest_limit))
                {
                    movable.setPositions(u);
                    reject("neighbor_below_min");
                    continue;
                }
                VectorXr r_trial;
                const bool finite = movable.residual(u_trial, r_trial);
                const VectorXr r_trial_s = finite ? restrictToS(r_trial) : VectorXr();
                const Real actual = finite ? Real(0.5 * (r_s.squaredNorm() - r_trial_s.squaredNorm())) : Real(0.0);
                if (!finite || !(actual > 0.0))
                {
                    reject(finite ? "actual_reduction_not_positive" : "residual_not_finite");
                    verification([&] { checkRestore(); }); // back to the accepted positions, and r recomputed there
                    continue;
                }
                const Real gain = actual / predicted;
                u = u_trial;
                r = r_trial;
                r_s = r_trial_s;
                cost = 0.5 * r_s.squaredNorm();
                used_lambda = lambda;
                used_gain = gain;
                used_step_max = step_max;
                used_nearest = trial_nearest;
                used_rejected = trial - 1;
                stage.largest_linear_residual = SMAX(stage.largest_linear_residual, linear_residual);
                stage.lambda_smallest = SMIN(stage.lambda_smallest, lambda);
                stage.lambda_largest = SMAX(stage.lambda_largest, lambda);
                stage.gain_smallest = SMIN(stage.gain_smallest, gain);
                stage.gain_largest = SMAX(stage.gain_largest, gain);
                lambda *= SMAX(Real(1.0 / 3.0), Real(1.0 - std::pow(2.0 * gain - 1.0, 3)));
                nu = 2.0;
                accepted = true;
            }
            if (!accepted)
                break;
            if (stage.largest_restore_error > LmSettings::restore_limit)
            {
                stage.status = StageStatus::restore_check_failed;
                break;
            }
            ++iteration;
            blockStatistics(r, s_particles, max_s, rms_s);
            cost_history.push_back(cost);
        }
        if (iteration == 0)
            stage.lambda_smallest = stage.gain_smallest = stage.gain_largest = 0.0;
        stage.iterations = iteration;
        // the end of the stage: r recomputed at the accepted positions (reported and tested, not a criterion of the stage)
        verification([&] { stage.final_restore_error = checkRestore(); });
        movable.setPositions(u);
        blockStatistics(r, s_particles, stage.max_end, stage.rms_end);
        stage.evaluations = movable.evaluations() - verification_evaluations - evaluations_at_begin - evaluations_at_stage;
        stage.seconds = movable.seconds() - verification_seconds - seconds_at_begin - seconds_at_stage;
        std::printf("[lm]   stage %zu: status %s, %d accepted steps, max h|Z^H| in S %.3e -> %.3e (RMS %.3e -> %.3e), %ld evaluations, %.1f s\n",
                    stage_index + 1, statusName(stage.status), stage.iterations, double(stage.max_start), double(stage.max_end),
                    double(stage.rms_start), double(stage.rms_end), stage.evaluations, stage.seconds);
        std::printf("[lm]   lambda first %.2e smallest %.2e largest %.2e, gain %.3f .. %.3f, largest linear residual %.1e, restore error %.1e (end %.1e), rejected:",
                    double(stage.lambda_first), double(stage.lambda_smallest), double(stage.lambda_largest), double(stage.gain_smallest),
                    double(stage.gain_largest), double(stage.largest_linear_residual), double(stage.largest_restore_error),
                    double(stage.final_restore_error));
        if (stage.rejections.empty())
            std::printf(" none");
        for (const auto &entry : stage.rejections)
            std::printf(" %s=%d", entry.first.c_str(), entry.second);
        std::printf("\n");
        const StageStatus status = stage.status;
        report.stages.push_back(stage);
        if (status != StageStatus::converged && status != StageStatus::max_iterations && status != StageStatus::stagnation_heuristic)
            break; // a failed check or an empty region: the stages after it would start from an unchecked state
    }
    movable.setPositions(u);
    blockStatistics(r, all_movable, report.max_movable_end, report.rms_movable_end);
    report.final_movable_spacing = movable.movableSpacing();
    report.evaluations = movable.evaluations() - verification_evaluations - evaluations_at_begin;
    report.verification_evaluations = verification_evaluations;
    report.seconds = movable.seconds() - verification_seconds - seconds_at_begin;
    return report;
}
//----------------------------------------------------------------------
//	The study: defects and gradient accuracy of one particle distribution.
//----------------------------------------------------------------------
struct StateMetrics
{
    Statistics defect[number_of_regions]; // h |Z^H| of the constant field
    size_t region_count[number_of_regions] = {};
    Real rms_error[number_of_fields][number_of_operators][number_of_regions] = {};
    Real max_error[number_of_fields][number_of_operators][number_of_regions] = {};
    Real defect_term[number_of_fields][number_of_regions] = {}; // RMS of |psi| |Z^H|
    Real identity[number_of_fields][2] = {};                    // max |g_cons - (g + psi Z)| / max |g_cons|: linear, Hessian-based
    Real conservation[number_of_operators] = {};                // compact field: |sum V g| / sum V |g|
    Real quadrature_reference = 0.0;                            // the same for the analytical gradient
    Real pair_asymmetry[2] = {}, missing_neighbors = 0.0;
    Real closed_against_direct[2] = {};
    Real movable_spacing = 0.0, global_spacing = 0.0;
    bool finite = true;
};
struct StudyResult
{
    bool finished = false;
    size_t particles = 0, movable = 0;
    Real smoothing_length = 0.0, support_radius = 0.0;
    StateMetrics p_relaxed, optimized;
    LmReport lm;
    Real displacement_max = 0.0, displacement_rms = 0.0, fixed_displacement_max = 0.0;
    double p_relaxation_seconds = 0.0;
    LmSettings settings;
    bool expect_infeasible = false; // DEFECT_EXPECT_INFEASIBLE=1: the test of the report of an infeasible start
} study;
bool inRegion(Real distance, int region, Real affected_radius)
{
    return region == 0 ? distance <= core_radius : region == 1 ? distance <= movable_radius : (distance > movable_radius && distance <= affected_radius);
}
StateMetrics measureState(const StdVec<Vecd> &state, BaseParticles &particles, DefectEvaluation &evaluation, Inner<> &inner,
                          MovableParticles &movable, const StdVec<Real> &start_distance, Real smoothing_length, Real affected_radius)
{
    const size_t total = particles.TotalRealParticles();
    Vecd *position = particles.getVariableDataByName<Vecd>("Position");
    for (size_t i = 0; i != total; ++i)
        position[i] = state[i];
    StateMetrics metrics;
    metrics.movable_spacing = movable.movableSpacing();
    metrics.global_spacing = movable.globalSpacing();
    evaluation.update();
    evaluation.updateLinearWeights();
    const Real *volume = particles.getVariableDataByName<Real>("VolumetricMeasure");
    StdVec<Vecd> z_linear, z_hessian;
    StdVec<Real> psi_scalar(total);
    for (int f = -1; f != number_of_fields; ++f) // f = -1: the compact field of the conservation check
    {
        const TestField &field = f < 0 ? test_bump : test_fields[f];
        Real *data = particles.getVariableDataByName<Real>(field.variable);
        for (size_t i = 0; i != total; ++i)
            data[i] = psi_scalar[i] = field.value(position[i]);
        const FieldGradients g = computeGradients(inner, particles, field.variable);
        const StdVec<Vecd> *gradients[number_of_operators] = {&g.linear_direct, &g.linear_conservative, &g.hessian_direct, &g.hessian_conservative};
        auto ratio = [](Real numerator, Real denominator) { return denominator > 1.0e-12 ? numerator / denominator : std::numeric_limits<Real>::quiet_NaN(); };
        const Real asymmetry[2] = {ratio(g.linear_pair_asymmetry, g.linear_pair_flux), ratio(g.hessian_pair_asymmetry, g.hessian_pair_flux)};
        for (int q = 0; q != 2; ++q)
        {
            metrics.pair_asymmetry[q] = SMAX(metrics.pair_asymmetry[q], asymmetry[q]);
            metrics.finite = metrics.finite && std::isfinite(asymmetry[q]);
        }
        metrics.missing_neighbors = SMAX(metrics.missing_neighbors, g.missing_neighbors);
        metrics.finite = metrics.finite && std::isfinite(g.missing_neighbors);
        if (f == field_constant)
        {
            z_linear = g.linear_defect;
            z_hessian = g.hessian_defect;
        }
        if (f < 0)
        {
            for (int o = 0; o != number_of_operators; ++o)
            {
                Vecd sum = Vecd::Zero();
                Real scale = 0.0;
                for (size_t i = 0; i != total; ++i)
                {
                    sum += volume[i] * (*gradients[o])[i];
                    scale += volume[i] * (*gradients[o])[i].norm();
                }
                metrics.conservation[o] = sum.norm() / scale;
            }
            Vecd sum = Vecd::Zero();
            Real scale = 0.0;
            for (size_t i = 0; i != total; ++i)
            {
                sum += volume[i] * field.gradient(position[i]);
                scale += volume[i] * field.gradient(position[i]).norm();
            }
            metrics.quadrature_reference = sum.norm() / scale;
            continue;
        }
        if (f == field_constant)
            for (size_t i = 0; i != total; ++i)
                for (int k = 0; k != number_of_regions; ++k)
                    if (inRegion(start_distance[i], k, affected_radius))
                    {
                        metrics.defect[k].add(smoothing_length * z_hessian[i].norm());
                        ++metrics.region_count[k];
                    }
        Statistics error[number_of_operators][number_of_regions], term[number_of_regions];
        for (size_t i = 0; i != total; ++i)
        {
            const Vecd exact = field.gradient(position[i]);
            for (int k = 0; k != number_of_regions; ++k)
                if (inRegion(start_distance[i], k, affected_radius))
                {
                    for (int o = 0; o != number_of_operators; ++o)
                        error[o][k].add(((*gradients[o])[i] - exact).norm());
                    term[k].add(std::abs(psi_scalar[i]) * z_hessian[i].norm());
                }
        }
        for (int k = 0; k != number_of_regions; ++k)
        {
            metrics.defect_term[f][k] = term[k].rms();
            metrics.finite = metrics.finite && !term[k].not_finite;
            for (int o = 0; o != number_of_operators; ++o)
            {
                metrics.rms_error[f][o][k] = error[o][k].rms();
                metrics.max_error[f][o][k] = error[o][k].max_value;
                metrics.finite = metrics.finite && !error[o][k].not_finite;
            }
        }
        // g_cons = g + psi Z with Z of the constant field (Z does not depend on the field)
        Real largest[2] = {}, difference[2] = {};
        for (size_t i = 0; i != total; ++i)
        {
            largest[0] = SMAX(largest[0], g.linear_conservative[i].norm());
            largest[1] = SMAX(largest[1], g.hessian_conservative[i].norm());
            difference[0] = SMAX(difference[0], (g.linear_conservative[i] - (g.linear_direct[i] + psi_scalar[i] * z_linear[i])).norm());
            difference[1] = SMAX(difference[1], (g.hessian_conservative[i] - (g.hessian_direct[i] + psi_scalar[i] * z_hessian[i])).norm());
            metrics.closed_against_direct[0] = SMAX(metrics.closed_against_direct[0], (g.linear_closed[i] - g.linear_direct[i]).norm() / (1.0 + g.linear_direct[i].norm()));
            metrics.closed_against_direct[1] = SMAX(metrics.closed_against_direct[1], (g.hessian_closed[i] - g.hessian_direct[i]).norm() / (1.0 + g.hessian_direct[i].norm()));
        }
        metrics.identity[f][0] = difference[0] / largest[0];
        metrics.identity[f][1] = difference[1] / largest[1];
    }
    for (int k = 0; k != number_of_regions; ++k)
        metrics.finite = metrics.finite && !metrics.defect[k].not_finite;
    return metrics;
}
void printMetrics(const char *name, const StateMetrics &s)
{
    std::printf("\n[%s] smallest distance: movable particles %.4f dp (constraint), all pairs %.4f dp (diagnostic)\n", name,
                double(s.movable_spacing), double(s.global_spacing));
    for (int k = 0; k != number_of_regions; ++k)
        std::printf("[%s]   h|Z^H| %-30s %5zu particles  RMS %.3e  max %.3e\n", name, region_labels[k], s.region_count[k],
                    double(s.defect[k].rms()), double(s.defect[k].max_value));
    for (int f : {field_smooth, field_gauss})
        for (int k = 0; k != number_of_regions; ++k)
        {
            std::printf("[%s]   RMS error of the gradient of %-28s %-30s", name, test_fields[f].label, region_labels[k]);
            for (int o = 0; o != number_of_operators; ++o)
                std::printf("  %s %.3e", operator_labels[o], double(s.rms_error[f][o][k]));
            std::printf("\n");
        }
    std::printf("[%s]   conservation of the compact field |sum V g| / sum V |g|:", name);
    for (int o = 0; o != number_of_operators; ++o)
        std::printf("  %s %.2e", operator_labels[o], double(s.conservation[o]));
    std::printf("  (analytical gradient %.2e), pair asymmetry %.1e %.1e, missing neighbors %.0f\n", double(s.quadrature_reference),
                double(s.pair_asymmetry[0]), double(s.pair_asymmetry[1]), double(s.missing_neighbors));
    Real identity_linear = 0.0, identity_hessian = 0.0;
    for (int f = 0; f != number_of_fields; ++f)
    {
        identity_linear = SMAX(identity_linear, s.identity[f][0]);
        identity_hessian = SMAX(identity_hessian, s.identity[f][1]);
    }
    std::printf("[%s]   g_cons = g + psi Z, max over the fields: linear %.2e, Hessian-based %.2e;  closed form against the library: %.1e %.1e\n", name,
                double(identity_linear), double(identity_hessian), double(s.closed_against_direct[0]), double(s.closed_against_direct[1]));
}
void runStudy(int ac, char *av[])
{
    particle_spacing = readEnvironmentReal("DEFECT_DP", particle_spacing, 0.005, 0.2);
    jitter_seed = unsigned(readEnvironmentReal("DEFECT_SEED", Real(jitter_seed), 0, 1.0e9));
    const int p_steps = int(readEnvironmentReal("DEFECT_P_STEPS", 5000, 10, 160000));
    const std::string state_save_prefix = readEnvironmentString("DEFECT_STATE_SAVE");
    const std::string state_load_path = readEnvironmentString("DEFECT_STATE_LOAD");
    if (!state_save_prefix.empty() && !state_load_path.empty())
    {
        std::cerr << "DEFECT_STATE_SAVE and DEFECT_STATE_LOAD cannot be combined." << std::endl;
        std::exit(EXIT_FAILURE);
    }
    LmSettings &settings = study.settings;
    settings.stages.clear();
    std::stringstream stage_list(readEnvironmentString("DEFECT_RHO", "0.25,0.45,0.6"));
    for (std::string item; std::getline(stage_list, item, ',');)
    {
        char *end = nullptr;
        const double value = std::strtod(item.c_str(), &end);
        if (end == item.c_str() || *end != '\0' || !(value >= 0.05 && value <= movable_radius) ||
            (!settings.stages.empty() && !(value > settings.stages.back())))
        {
            std::cerr << "DEFECT_RHO must be an increasing list of radii in [0.05, " << movable_radius << "]." << std::endl;
            std::exit(EXIT_FAILURE);
        }
        settings.stages.push_back(Real(value));
    }
    settings.eps = readEnvironmentReal("DEFECT_EPS", settings.eps, 1.0e-10, 1.0e-2);
    settings.step_max = readEnvironmentReal("DEFECT_STEP_MAX", settings.step_max, 1.0e-6, 1.0);
    settings.nearest_limit = readEnvironmentReal("DEFECT_NN_MIN", settings.nearest_limit, 0.1, 1.0);
    settings.tolerance = readEnvironmentReal("DEFECT_TOL", settings.tolerance, 1.0e-14, 1.0);
    settings.max_iterations = int(readEnvironmentReal("DEFECT_MAX_ITER", Real(settings.max_iterations), 0.0, 100000.0));
    settings.stagnation = readEnvironmentReal("DEFECT_STAG", settings.stagnation, 0.0, 1.0);
    study.expect_infeasible = readEnvironmentReal("DEFECT_EXPECT_INFEASIBLE", 0.0, 0.0, 1.0) > 0.5;

    BoundingBoxd system_domain_bounds(Vecd(-1.5 * circle_radius, -1.5 * circle_radius), Vecd(1.5 * circle_radius, 1.5 * circle_radius));
    SPHSystem sph_system(system_domain_bounds, particle_spacing);
    sph_system.handleCommandlineOptions(ac, av);
    RealBody circle(sph_system, makeShared<CircleBody>("Circle"));
    circle.defineBodyLevelSetShape(2.0);
    circle.generateParticles<BaseParticles, Lattice>();
    BaseParticles &particles = circle.getBaseParticles();
    for (const TestField &field : test_fields)
        particles.registerStateVariable<Real>(field.variable);
    particles.registerStateVariable<Real>(test_bump.variable);
    // the standard relaxation uses the standard relation, everything else the relation of the CK dynamics
    InnerRelation circle_inner(circle);
    Inner<> circle_inner_ck(circle);
    using namespace relax_dynamics;
    RelaxationStepLevelSetCorrectionInner relaxation_step_inner(circle_inner);
    DefectEvaluation evaluation(circle, circle_inner_ck);

    const size_t total = particles.TotalRealParticles();
    Vecd *position = particles.getVariableDataByName<Vecd>("Position");
    applySeededJitter(position, total, jitter_ratio * particle_spacing, jitter_seed);
    relaxation_step_inner.SurfaceBounding().exec();
    circle.updateCellLinkedList();
    const StdVec<Vecd> jittered_state(position, position + total);
    Real *constant = particles.getVariableDataByName<Real>("Constant");
    for (size_t i = 0; i != total; ++i)
        constant[i] = 1.0;
    const Real smoothing_length = circle.getSPHAdaptation().ReferenceSmoothingLength();
    const Real support_radius = circle.getSPHAdaptation().getKernel()->CutOffRadius();
    const Real affected_radius = movable_radius + 2.0 * support_radius; // the fixed particles whose Z^H depends on the moved ones
    study.particles = total;
    study.smoothing_length = smoothing_length;
    study.support_radius = support_radius;
    std::printf("[setup] dp=%g seed=%u particles=%zu h=%g support_radius=%g stages:", double(particle_spacing), jitter_seed, total,
                double(smoothing_length), double(support_radius));
    for (Real rho : settings.stages)
        std::printf(" %.2f", double(rho));
    std::printf("\n");

    //	The P-relaxed state: relaxed here, or loaded from a state file (after the file has been checked against this run and Z^H of the
    //	reloaded state has been recomputed and compared with the one of the file).
    if (state_load_path.empty())
    {
        const auto begin = Clock::now();
        for (int step = 0; step != p_steps; ++step)
            relaxation_step_inner.exec();
        study.p_relaxation_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
        std::printf("[p-relaxation] %d steps, %.1f s\n", p_steps, study.p_relaxation_seconds);
    }
    else
    {
        StdVec<Vecd> loaded, z_file;
        readState(state_load_path, jittered_state.data(), total, smoothing_length, loaded, z_file);
        for (size_t i = 0; i != total; ++i)
            position[i] = loaded[i];
        evaluation.update();
        const Vecd *z_now = particles.getVariableDataByName<Vecd>("ConstantHessianDefect");
        Real largest = 0.0, difference = 0.0;
        for (size_t i = 0; i != total; ++i)
        {
            largest = SMAX(largest, z_file[i].norm());
            difference = SMAX(difference, (z_now[i] - z_file[i]).norm());
        }
        std::printf("[state] %s: reload check max|Z^H(reloaded) - Z^H(file)| / max|Z^H| = %.2e\n", state_load_path.c_str(), double(difference / largest));
        if (!(difference <= 1.0e-8 * largest))
        {
            std::cerr << "The reloaded state does not reproduce Z^H of the file." << std::endl;
            std::exit(EXIT_FAILURE);
        }
    }
    evaluation.update();
    const StdVec<Vecd> p_state(position, position + total);
    if (!state_save_prefix.empty())
        writeState(stateFileName(state_save_prefix), jittered_state.data(), position,
                   particles.getVariableDataByName<Vecd>("ConstantHessianDefect"), total, smoothing_length);
    StdVec<Real> start_distance(total);
    for (size_t i = 0; i != total; ++i)
        start_distance[i] = p_state[i].norm();

    MovableParticles movable(particles, evaluation, smoothing_length, support_radius);
    study.movable = movable.size();
    study.p_relaxed = measureState(p_state, particles, evaluation, circle_inner_ck, movable, start_distance, smoothing_length, affected_radius);
    printMetrics("P-relaxed", study.p_relaxed);

    char file_name[160];
    std::snprintf(file_name, sizeof(file_name), "hessian_defect_lm_dp%g_history.csv", double(particle_spacing));
    std::ofstream history(file_name);
    for (size_t i = 0; i != total; ++i)
        position[i] = p_state[i];
    study.lm = runLevenbergMarquardt(movable, settings, history);
    history.close();
    StdVec<Vecd> lm_state = p_state;
    if (study.lm.initial_state_feasible)
    {
        movable.setPositions(study.lm.u);
        lm_state.assign(position, position + total);
        Real square = 0.0;
        for (size_t i = 0; i != total; ++i)
        {
            const Real displacement = (lm_state[i] - p_state[i]).norm() / particle_spacing;
            if (start_distance[i] < movable_radius)
            {
                study.displacement_max = SMAX(study.displacement_max, displacement);
                square += displacement * displacement;
            }
            else
                study.fixed_displacement_max = SMAX(study.fixed_displacement_max, displacement);
        }
        study.displacement_rms = std::sqrt(square / Real(movable.size()));
    }
    study.optimized = measureState(lm_state, particles, evaluation, circle_inner_ck, movable, start_distance, smoothing_length, affected_radius);
    printMetrics("optimized", study.optimized);
    std::printf("\n[lm-total] %zu movable particles; solver %ld evaluations %.1f s; checks %ld evaluations; displacement from the P-relaxed state: max %.4f dp, RMS %.4f dp, fixed particles max %.1e dp\n",
                movable.size(), study.lm.evaluations, study.lm.seconds, study.lm.verification_evaluations, double(study.displacement_max),
                double(study.displacement_rms), double(study.fixed_displacement_max));

    std::snprintf(file_name, sizeof(file_name), "hessian_defect_lm_dp%g_positions.csv", double(particle_spacing));
    std::ofstream positions_file(file_name);
    positions_file << std::setprecision(17) << "index,x0,y0,x,y,movable\n";
    for (size_t i = 0; i != total; ++i)
        positions_file << i << "," << p_state[i][0] << "," << p_state[i][1] << "," << lm_state[i][0] << "," << lm_state[i][1] << ","
                       << (start_distance[i] < movable_radius ? 1 : 0) << "\n";
    std::snprintf(file_name, sizeof(file_name), "hessian_defect_lm_dp%g_accuracy.csv", double(particle_spacing));
    std::ofstream accuracy_file(file_name);
    accuracy_file << std::setprecision(10) << "state,field,operator,region,particles,rms_error,max_error,rms_psi_times_ZH\n";
    const StateMetrics *states[2] = {&study.p_relaxed, &study.optimized};
    const char *state_names[2] = {"P", "LM"};
    for (int s = 0; s != 2; ++s)
        for (int f = 0; f != number_of_fields; ++f)
            for (int o = 0; o != number_of_operators; ++o)
                for (int k = 0; k != number_of_regions; ++k)
                    accuracy_file << state_names[s] << ",\"" << test_fields[f].label << "\"," << operator_labels[o] << ",\"" << region_labels[k] << "\","
                                  << states[s]->region_count[k] << "," << states[s]->rms_error[f][o][k] << "," << states[s]->max_error[f][o][k] << ","
                                  << states[s]->defect_term[f][k] << "\n";
    study.finished = true;
}
//----------------------------------------------------------------------
//	Regression tests. The ctest runs dp 0.1 with the continuation rho = 0.25, 0.45, 0.6 from a fresh P relaxation (seed 1234).
//	The thresholds were set from 22 runs: the seeds 1234 and 1..7 in two passes and 6 repeats of seed 1234 (see README.md).
//	Relative to the worst value seen, the limits on the defect reduction are about 3 times looser, the limits on the error
//	ratios leave about 4 times the largest excess over 1, and the round-off limits are more than 100 times looser. Whether
//	the last stage reaches the tolerance depends on the start (3 of the 8 seeds do, the others stop by the stagnation
//	heuristic at 1e-5 .. 1.6e-4), so it is not tested.
//	worst seen (22 runs) | threshold
//----------------------------------------------------------------------
namespace thresholds
{
constexpr Real defect_reduction_max = 1.0e2;  // max h|Z^H| of the movable particles, start / end: >= 264 | > 100
constexpr Real defect_reduction_rms = 1.0e2;  // RMS h|Z^H| of the movable particles, start / end: >= 287 | > 100
constexpr Real defect_reduction_core = 5.0e1; // RMS h|Z^H| in the core (r <= 0.25), P-relaxed / optimized: >= 156 | > 50
constexpr Real conservation = 1.0e-12;        // |sum V g| / sum V |g| of the conservative forms, pair asymmetry: <= 4.3e-16 | < 1e-12
constexpr Real identity = 1.0e-12;            // g_cons = g + psi Z, relative to max |g_cons|: <= 3.1e-15 | < 1e-12
constexpr Real closed_form = 1.0e-10;         // the weights reproduce the gradient of the library: <= 8.2e-13 | < 1e-10
constexpr Real ratio_optimized = 1.02;        // conservative / original RMS error in the core, optimized: 0.9987 .. 1.0050 | < 1.02
constexpr Real original_changes = 1.05;       // RMS error of the original form in the core, optimized / P-relaxed: 0.975 .. 1.012 | < 1.05
constexpr Real global_spacing_min = 0.75;     // smallest distance of all pairs (diagnostic): >= 0.808 | >= 0.75
} // namespace thresholds
#define REQUIRE_FINISHED() ASSERT_TRUE(study.finished)
TEST(InfeasibleStart, IsReportedAndNothingIsOptimized)
{
    // DEFECT_NN_MIN above the smallest distance of the P-relaxed state: not an optimization failure, no stage is run
    REQUIRE_FINISHED();
    EXPECT_FALSE(study.lm.initial_state_feasible);
    EXPECT_LT(study.lm.initial_movable_spacing, study.settings.nearest_limit);
    EXPECT_TRUE(study.lm.stages.empty());
    EXPECT_EQ(study.lm.evaluations, 0);
    EXPECT_EQ(study.displacement_max, 0.0);
    EXPECT_EQ(study.fixed_displacement_max, 0.0);
    EXPECT_TRUE(study.p_relaxed.finite);
}
TEST(Optimization, StartSatisfiesTheSpacingConstraint)
{
    REQUIRE_FINISHED();
    EXPECT_TRUE(study.lm.initial_state_feasible) << "the start violates the constraint (smallest distance of a movable particle "
                                                 << study.lm.initial_movable_spacing << " dp, limit " << study.settings.nearest_limit << " dp)";
}
TEST(Optimization, NoStageEndsWithAFailedCheck)
{
    // Whether a stage converges depends on the start (see the README): the statuses allowed here end a stage without a failed
    // check; the defect reduction is tested below by factors.
    REQUIRE_FINISHED();
    ASSERT_TRUE(study.lm.initial_state_feasible);
    ASSERT_EQ(study.lm.stages.size(), study.settings.stages.size());
    for (const StageReport &stage : study.lm.stages)
    {
        EXPECT_TRUE(stage.status == StageStatus::converged || stage.status == StageStatus::max_iterations ||
                    stage.status == StageStatus::stagnation_heuristic)
            << "rho " << stage.rho << ": " << statusName(stage.status);
        EXPECT_LT(stage.jacobian_check, LmSettings::jacobian_check_limit) << "rho " << stage.rho;
        EXPECT_LT(stage.gain_check, LmSettings::gain_check_limit) << "rho " << stage.rho;
        EXPECT_LT(stage.final_restore_error, LmSettings::restore_limit) << "rho " << stage.rho;
        EXPECT_GT(stage.particles_in_s, size_t(0));
        EXPECT_LT(stage.max_end, stage.max_start) << "rho " << stage.rho;
    }
}
TEST(Optimization, ReducesTheDefectOfTheMovableParticles)
{
    REQUIRE_FINISHED();
    ASSERT_TRUE(study.lm.initial_state_feasible);
    EXPECT_GT(study.lm.max_movable_start / study.lm.max_movable_end, thresholds::defect_reduction_max);
    EXPECT_GT(study.lm.rms_movable_start / study.lm.rms_movable_end, thresholds::defect_reduction_rms);
    EXPECT_GT(study.p_relaxed.defect[0].rms() / study.optimized.defect[0].rms(), thresholds::defect_reduction_core);
}
TEST(Optimization, FixedParticlesStayAndSpacingHolds)
{
    REQUIRE_FINISHED();
    ASSERT_TRUE(study.lm.initial_state_feasible);
    EXPECT_EQ(study.fixed_displacement_max, 0.0);
    EXPECT_GE(study.optimized.movable_spacing, study.settings.nearest_limit); // the constraint, pairs with a movable particle
    EXPECT_GE(study.optimized.global_spacing, thresholds::global_spacing_min); // diagnostic of all pairs, fixed ones included
    EXPECT_GE(study.p_relaxed.global_spacing, thresholds::global_spacing_min);
    EXPECT_GT(study.displacement_max, 0.0);
}
TEST(Finite, AllValuesAreFinite)
{
    REQUIRE_FINISHED();
    EXPECT_TRUE(study.p_relaxed.finite);
    EXPECT_TRUE(study.optimized.finite);
    EXPECT_TRUE(study.lm.u.allFinite());
    EXPECT_TRUE(std::isfinite(study.lm.max_movable_end) && std::isfinite(study.lm.rms_movable_end));
}
TEST(Conservation, ConservativeFormsConserveOnBothDistributions)
{
    REQUIRE_FINISHED();
    for (const StateMetrics *s : {&study.p_relaxed, &study.optimized})
    {
        EXPECT_LT(s->conservation[op_linear_conservative], thresholds::conservation);
        EXPECT_LT(s->conservation[op_hessian_conservative], thresholds::conservation);
        EXPECT_LT(s->pair_asymmetry[0], thresholds::conservation);
        EXPECT_LT(s->pair_asymmetry[1], thresholds::conservation);
        EXPECT_EQ(s->missing_neighbors, 0.0);
    }
}
TEST(Identity, ConservativeMinusDifferenceIsFieldTimesDefect)
{
    REQUIRE_FINISHED();
    for (const StateMetrics *s : {&study.p_relaxed, &study.optimized})
    {
        for (int f = 0; f != number_of_fields; ++f)
        {
            EXPECT_LT(s->identity[f][0], thresholds::identity) << test_fields[f].label;
            EXPECT_LT(s->identity[f][1], thresholds::identity) << test_fields[f].label;
        }
        EXPECT_LT(s->closed_against_direct[0], thresholds::closed_form);
        EXPECT_LT(s->closed_against_direct[1], thresholds::closed_form);
    }
}
TEST(Accuracy, ConservativeHessianGradientRecoversTheOriginalFormInTheCore)
{
    REQUIRE_FINISHED();
    ASSERT_TRUE(study.lm.initial_state_feasible);
    for (int f : {field_smooth, field_gauss})
    {
        const Real original = study.optimized.rms_error[f][op_hessian][0];
        const Real conservative = study.optimized.rms_error[f][op_hessian_conservative][0];
        EXPECT_LT(conservative, thresholds::ratio_optimized * original) << test_fields[f].label;
        EXPECT_LT(study.optimized.rms_error[f][op_hessian][0], thresholds::original_changes * study.p_relaxed.rms_error[f][op_hessian][0]) << test_fields[f].label;
        // the conservative form has a smaller error on the optimized particles than on the P-relaxed ones
        EXPECT_LT(conservative, study.p_relaxed.rms_error[f][op_hessian_conservative][0]) << test_fields[f].label;
    }
}
int main(int ac, char *av[])
{
    if (sizeof(Real) != sizeof(double))
    {
        std::cout << "hessian_defect_lm needs double precision (the Jacobian and the solve): skipped." << std::endl;
        return EXIT_SUCCESS;
    }
    runStudy(ac, av);
    testing::InitGoogleTest(&ac, av);
    // the infeasible-start test runs only with DEFECT_EXPECT_INFEASIBLE=1, all the others without it
    if (testing::GTEST_FLAG(filter) == "*")
        testing::GTEST_FLAG(filter) = study.expect_infeasible ? "InfeasibleStart.*" : "-InfeasibleStart.*";
    return RUN_ALL_TESTS();
}
