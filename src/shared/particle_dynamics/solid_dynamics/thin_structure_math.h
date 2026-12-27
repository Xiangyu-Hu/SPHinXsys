/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	thin_structure_dynamics.h
 * @brief 	Here, we define the math operation for thin structure dynamics.
 * @details We consider here a weakly compressible solids.
 * @author	Dong Wu, Chi Zhang and Xiangyu Hu
 */

#ifndef THIN_STRUCTURE_MATH_H
#define THIN_STRUCTURE_MATH_H

#include "base_local_dynamics.h"
#include "base_kernel.h"
#include "elastic_solid.h"
#include "weakly_compressible_fluid.h"

#include <tuple>

namespace SPH
{
namespace thin_structure_dynamics
{
/**
 * Each of these basic vector rotations appears counterclockwise
 * when the axis about which they occur points toward the observer,
 * and the coordinate system is right-handed.
 */
inline Vec2d getVectorAfterThinStructureRotation(const Vec2d &initial_vector, const Vec2d &rotation_angles)
{
    /**The rotation matrix. */
    Real sin_angle = sin(rotation_angles[0]);
    Real cos_angle = cos(rotation_angles[0]);

    Mat2d rotation_matrix{
        {cos_angle, sin_angle},  // First row
        {-sin_angle, cos_angle}, // Second row
    };

    return rotation_matrix * initial_vector;
}
inline Vec3d getVectorAfterThinStructureRotation(const Vec3d &initial_vector, const Vec3d &rotation_angles)
{
    /**The rotation matrix is the rotation around Y-axis \times rotation around X-axis. */
    Real sin_angle_x = sin(rotation_angles[0]);
    Real cos_angle_x = cos(rotation_angles[0]);

    Real sin_angle_y = sin(rotation_angles[1]);
    Real cos_angle_y = cos(rotation_angles[1]);

    Mat3d rotation_matrix = Mat3d{
                                {cos_angle_y, 0.0, sin_angle_y},
                                {0.0, 1.0, 0.0},
                                {-sin_angle_y, 0.0, cos_angle_y},
                            } *
                            Mat3d{
                                {1.0, 0.0, 0.0},
                                {0.0, cos_angle_x, -sin_angle_x},
                                {0.0, sin_angle_x, cos_angle_x},
                            };

    return rotation_matrix * initial_vector;
}

/** Vector change rate after rotation. */
inline Vec2d getVectorChangeRateAfterThinStructureRotation(const Vec2d &initial_vector, const Vec2d &rotation_angles, const Vec2d &angular_vel)
{
    return Vec2d(cos(rotation_angles[0]) * angular_vel[0], -sin(rotation_angles[0]) * angular_vel[0]);
}
inline Vec3d getVectorChangeRateAfterThinStructureRotation(const Vec3d &initial_vector, const Vec3d &rotation_angles, const Vec3d &angular_vel)
{
    Real sin_rotation_0 = sin(rotation_angles[0]);
    Real cos_rotation_0 = cos(rotation_angles[0]);

    Real sin_rotation_1 = sin(rotation_angles[1]);
    Real cos_rotation_1 = cos(rotation_angles[1]);

    Real dpseudo_n_dt_0 = -sin_rotation_0 * sin_rotation_1 * angular_vel[0] + cos_rotation_0 * cos_rotation_1 * angular_vel[1];
    Real dpseudo_n_dt_1 = -cos_rotation_0 * angular_vel[0];
    Real dpseudo_n_dt_2 = -sin_rotation_0 * cos_rotation_1 * angular_vel[0] - cos_rotation_0 * sin_rotation_1 * angular_vel[1];

    return Vec3d(dpseudo_n_dt_0, dpseudo_n_dt_1, dpseudo_n_dt_2);
}

/** get the rotation from pseudo-normal for finite deformation. */
inline Vec2d getRotationFromPseudoNormal(const Vec2d &dpseudo_n_d2t, const Vec2d &rotation, const Vec2d &angular_vel, Real dt)
{
    Real cos_rotation_0 = cos(rotation[0]);
    Real sin_rotation_0 = sin(rotation[0]);

    Real angle_vel_dt_0 = cos_rotation_0 * (dpseudo_n_d2t[0] + sin_rotation_0 * angular_vel[0] * angular_vel[0]) - sin_rotation_0 * (dpseudo_n_d2t[1] + cos_rotation_0 * angular_vel[0] * angular_vel[0]);

    return Vec2d(angle_vel_dt_0, 0.0);
}
inline Vec3d getRotationFromPseudoNormal(const Vec3d &dpseudo_n_d2t, const Vec3d &rotation, const Vec3d &angular_vel, Real dt)
{
    Real sin_rotation_0 = sin(rotation[0]);
    Real cos_rotation_0 = cos(rotation[0]);
    Real sin_rotation_1 = sin(rotation[1]);
    Real cos_rotation_1 = cos(rotation[1]);

    Real rotation_0_a = -(dpseudo_n_d2t[2] * cos_rotation_1 + dpseudo_n_d2t[0] * sin_rotation_1 + angular_vel[1] * angular_vel[1] * cos_rotation_0 + angular_vel[0] * angular_vel[0] * cos_rotation_0);
    Real rotation_0_b = sin_rotation_0 * angular_vel[0] * angular_vel[0] - dpseudo_n_d2t[1];
    Real angle_vel_dt_0 = sin_rotation_0 * rotation_0_a + cos_rotation_0 * rotation_0_b;

    Real rotation_1_a = dpseudo_n_d2t[0] * cos_rotation_1 - dpseudo_n_d2t[2] * sin_rotation_1 + 2.0 * angular_vel[1] * angular_vel[0] * sin_rotation_0;
    Real rotation_1_b1 = dpseudo_n_d2t[0] * cos_rotation_0 + angular_vel[1] * angular_vel[1] * cos_rotation_0 * cos_rotation_0 * sin_rotation_1 + angular_vel[0] * angular_vel[0] * sin_rotation_1 - dpseudo_n_d2t[1] * sin_rotation_1 * sin_rotation_0 + 2.0 * angular_vel[1] * angular_vel[0] * cos_rotation_1 * cos_rotation_0 * sin_rotation_0;
    Real rotation_1_b2 = -(dpseudo_n_d2t[2] * cos_rotation_0 + angular_vel[1] * angular_vel[1] * cos_rotation_1 * cos_rotation_0 * cos_rotation_0 + angular_vel[0] * angular_vel[0] * cos_rotation_1 - dpseudo_n_d2t[1] * cos_rotation_1 * sin_rotation_0 - 2.0 * angular_vel[1] * angular_vel[0] * cos_rotation_0 * sin_rotation_1 * sin_rotation_0);
    Real angle_vel_dt_1 = rotation_1_a * rotation_1_a * (rotation_1_b1 * cos_rotation_1 + rotation_1_b2 * sin_rotation_1) / (rotation_1_b1 * rotation_1_b1 + rotation_1_b2 * rotation_1_b2 + Eps);

    return Vec3d(angle_vel_dt_0, angle_vel_dt_1, 0.0);
}

/** get the current normal direction from deformation gradient tensor. */
Vec2d getNormalFromDeformationGradientTensor(const Mat2d &F);
Vec3d getNormalFromDeformationGradientTensor(const Mat3d &F);

/** get variable jump form gradient tensor. */
inline Vecd getLinearVariableJump(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                           const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value)
{
    return particle_i_value - particle_j_value - 0.5 * r_ij * (gradient_particle_i_value + gradient_particle_j_value) * e_ij;
}
Vecd getWENOVariableJump(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                         const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value);

/** predict mid-point value by applying WENO reconstruction. */
Vecd getWENOStateWithStencilPoints(const Vecd &v1, const Vecd &v2, const Vecd &v3, const Vecd &v4);
Vecd getWENOLeftState(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                      const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value);
Vecd getWENORightState(const Vecd &e_ij, const Real &r_ij, const Vecd &particle_i_value,
                       const Matd &gradient_particle_i_value, const Vecd &particle_j_value, const Matd &gradient_particle_j_value);

/** get the corrected Eulerian Almansi strain tensor according to plane stress problem. */
Mat2d getCorrectedAlmansiStrain(const Mat2d &current_local_almansi_strain, const Real &nu_);
Mat3d getCorrectedAlmansiStrain(const Mat3d &current_local_almansi_strain, const Real &nu_);

/** get the correction matrix. */
inline Mat2d getCorrectionMatrix(const Mat2d &local_deformation_part_one)
{
    Real one_over_local_deformation = 1.0 / local_deformation_part_one(0, 0);
    return Mat2d{
        {one_over_local_deformation, 0},
        {0, 0},
    };
}
inline Mat3d getCorrectionMatrix(const Mat3d &local_deformation_part_one)
{
    Mat3d correction_matrix = Mat3d::Zero();
    correction_matrix.block<2, 2>(0, 0) = local_deformation_part_one.block<2, 2>(0, 0).inverse();
    return correction_matrix;
}

/** get curvature. */
std::tuple<Real, Real> get_principle_curvatures(const Mat2d &dn);
std::tuple<Real, Real> get_principle_curvatures(const Mat3d &dn);
} // namespace thin_structure_dynamics
} // namespace SPH
#endif // THIN_STRUCTURE_MATH_H