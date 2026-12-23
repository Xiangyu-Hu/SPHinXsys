#include "thin_structure_math.h"

namespace SPH
{
//=====================================================================================================//
namespace thin_structure_dynamics
{
//=================================================================================================//
Vec2d getNormalFromDeformationGradientTensor(const Mat2d &F)
{
    return Vec2d(-F.col(0)[1], F.col(0)[0]).normalized();
}
//=================================================================================================//
Vec3d getNormalFromDeformationGradientTensor(const Mat3d &F)
{
    return F.col(0).cross(F.col(1)).normalized();
}
//=================================================================================================//
Vecd getWENOVariableJump(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                         const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value)
{
    return getWENOLeftState(e_ij, r_ij, particle_i_value,
                            gradient_particle_i_value, particle_j_value, gradient_particle_j_value) -
           getWENORightState(e_ij, r_ij, particle_i_value,
                             gradient_particle_i_value, particle_j_value, gradient_particle_j_value);
}
//=================================================================================================//
Vecd getWENOStateWithStencilPoints(const Vecd &v1, const Vecd &v2, const Vecd &v3, const Vecd &v4)
{
    Vecd f1 = 0.5 * v2 + 0.5 * v3;
    Vecd f2 = -0.5 * v1 + 1.5 * v2;
    Vecd f3 = v2 / 3.0 + 5.0 * v3 / 6.0 - v4 / 6.0;

    Real epsilon = 1.0e-6;
    Real s1 = (v2 - v3).dot(v2 - v3) + epsilon;
    Real s2 = (v2 - v1).dot(v2 - v1) + epsilon;
    Real s3 = (3.0 * v2 - 4.0 * v3 + v4).dot(3.0 * v2 - 4.0 * v3 + v4) / 4.0 + 13.0 * (v2 - 2.0 * v3 + v4).dot(v2 - 2.0 * v3 + v4) / 12.0 + epsilon;
    Real s12 = 13.0 * (v1 - 2.0 * v2 + v3).dot(v1 - 2.0 * v2 + v3) / 12.0 + (v1 - v3).dot(v1 - v3) / 4.0 + epsilon;
    Real s4 = (v1.dot(6649.0 * v1 - 30414.0 * v2 + 23094.0 * v3 - 5978.0 * v4) + 3.0 * v2.dot(13667.0 * v2 - 23534.0 * v3 + 6338.0 * v4) + 3.0 * v3.dot(11147.0 * v3 - 6458.0 * v4) + 3169.0 * v4.dot(v4)) / 2880.0;
    Real tau_4 = s4 - 0.5 * (s1 + s2);

    Real alpha_1 = (1.0 + (tau_4 / s1) * (tau_4 / s12)) / 3.0;
    Real alpha_2 = (1.0 + (tau_4 / s2) * (tau_4 / s12)) / 6.0;
    Real alpha_3 = (1.0 + tau_4 / s3) / 2.0;
    Real w_1 = alpha_1 / (alpha_1 + alpha_2 + alpha_3);
    Real w_2 = alpha_2 / (alpha_1 + alpha_2 + alpha_3);
    Real w_3 = alpha_3 / (alpha_1 + alpha_2 + alpha_3);

    return w_1 * f1 + w_2 * f2 + w_3 * f3;
}
//=================================================================================================//
Vecd getWENOLeftState(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                      const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value)
{
    Vecd v1 = particle_i_value + gradient_particle_i_value * e_ij * r_ij;
    Vecd v2 = particle_i_value;
    Vecd v3 = particle_j_value;
    Vecd v4 = particle_j_value - gradient_particle_j_value * e_ij * r_ij;

    return getWENOStateWithStencilPoints(v1, v2, v3, v4);
}
//=================================================================================================//
Vecd getWENORightState(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                       const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value)
{
    Vecd v1 = particle_j_value - gradient_particle_j_value * e_ij * r_ij;
    Vecd v2 = particle_j_value;
    Vecd v3 = particle_i_value;
    Vecd v4 = particle_i_value + gradient_particle_i_value * e_ij * r_ij;

    return getWENOStateWithStencilPoints(v1, v2, v3, v4);
}
//=================================================================================================//
Mat2d getCorrectedAlmansiStrain(const Mat2d &current_local_almansi_strain, const Real &nu_)
{
    Mat2d corrected_almansi_strain = current_local_almansi_strain;
    corrected_almansi_strain(1, 1) = -nu_ * current_local_almansi_strain(0, 0) / (1.0 - nu_);
    return corrected_almansi_strain;
}
//=================================================================================================//
Mat3d getCorrectedAlmansiStrain(const Mat3d &current_local_almansi_strain, const Real &nu_)
{
    Mat3d corrected_almansi_strain = current_local_almansi_strain;
    corrected_almansi_strain(2, 2) = -nu_ * (current_local_almansi_strain(0, 0) + current_local_almansi_strain(1, 1)) / (1.0 - nu_);
    return corrected_almansi_strain;
}
//=================================================================================================//
std::tuple<Real, Real> get_principle_curvatures(const Mat2d &dn)
{
    return {dn.trace(), 0};
}
//=================================================================================================//
std::tuple<Real, Real> get_principle_curvatures(const Mat3d &dn)
{
    Real H = 0.5 * dn.trace();
    Real K = dn(0, 0) * dn(1, 1) + dn(0, 0) * dn(2, 2) + dn(1, 1) * dn(2, 2) -
             dn(0, 1) * dn(1, 0) - dn(0, 2) * dn(2, 0) - dn(1, 2) * dn(2, 1);
    Real root = H * H - K;
    if (root <= 0)
        return {H, H};
    Real sqrt_root = sqrt(root);
    return {H + sqrt_root, H - sqrt_root};
}
//=================================================================================================//
} // namespace thin_structure_dynamics
} // namespace SPH
