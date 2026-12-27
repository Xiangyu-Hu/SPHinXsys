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
 * @file 	vector_functions.h
 * @brief 	Basic functions for vector type data.
 * @author	Chi Zhang and Xiangyu Hu
 */
#ifndef VECTOR_FUNCTIONS_H
#define VECTOR_FUNCTIONS_H

#include "data_type.h"

#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/SVD>

#include <cassert>

namespace SPH
{
Vec2d FirstAxisVector(const Vec2d &zero_vector);
Vec3d FirstAxisVector(const Vec3d &zero_vector);

inline Vec3d downToVecd(const Vec3d &input, const Vec3d &zero_vector) { return input; };
inline Vec2d downToVecd(const Vec3d &input, const Vec2d &zero_vector)
{
    return Vec2d(input[0], input[1]);
};

inline Vec3d upgradeToVec3d(const Real &input)
{
    return Vec3d(input, 0.0, 0.0);
};
inline Vec3d upgradeToVec3d(const Vec2d &input)
{
    return Vec3d(input[0], input[1], 0.0);
};
inline Vec3d upgradeToVec3d(const Vec3d &input) { return input; };

inline Mat3d upgradeToMat3d(const Mat2d &input)
{
    Mat3d output = Mat3d::Zero();
    output.block<2, 2>(0, 0) = input;
    return output;
};
inline Mat3d upgradeToMat3d(const Mat3d &input) { return input; };

Mat2d getAverageValue(const Mat2d &A, const Mat2d &B);
Mat3d getAverageValue(const Mat3d &A, const Mat3d &B);
Mat2d inverseCholeskyDecomposition(const Mat2d &A);
Mat3d inverseCholeskyDecomposition(const Mat3d &A);

/** Real dot product between two matrices, resulting in a scalar value (sum of products of element-wise) */
Real CalculateBiDotProduct(Mat2d Matrix1, Mat2d Matrix2); // calculate Real dot
Real CalculateBiDotProduct(Mat3d Matrix1, Mat3d Matrix2); // calculate Real dot

/** get transformation matrix. */
inline Mat2d getTransformationMatrix(const Vec2d &direction_of_y)
{
    Mat2d transformation_matrix = Mat2d::Zero();
    transformation_matrix(0, 0) = direction_of_y[1];
    transformation_matrix(0, 1) = -direction_of_y[0];
    transformation_matrix(1, 0) = direction_of_y[0];
    transformation_matrix(1, 1) = direction_of_y[1];

    return transformation_matrix;
}
inline Mat3d getTransformationMatrix(const Vec3d &direction_of_z)
{
    Mat3d transformation_matrix = Mat3d::Zero();
    Real temp = 1.0 + direction_of_z[2];
    Real fraction = temp / (temp * temp + Eps);
    transformation_matrix(0, 0) = direction_of_z[2] + pow(direction_of_z[1], 2) * fraction;
    transformation_matrix(0, 1) = -direction_of_z[0] * direction_of_z[1] * fraction;
    transformation_matrix(0, 2) = -direction_of_z[0];
    transformation_matrix(1, 0) = transformation_matrix(0, 1);
    transformation_matrix(1, 1) = direction_of_z[2] + pow(direction_of_z[0], 2) * fraction;
    transformation_matrix(1, 2) = -direction_of_z[1];
    transformation_matrix(2, 0) = direction_of_z[0];
    transformation_matrix(2, 1) = direction_of_z[1];
    transformation_matrix(2, 2) = direction_of_z[2];

    return transformation_matrix;
}
Mat3d getTransformationMatrix(const Vec3d &direction_of_z, const Vec3d &direction_of_y);

template <typename VecType>
Real getCosineOfAngleBetweenTwoVectors(const VecType &vector_1, const VecType &vector_2)
{
    return vector_1.dot(vector_2) / (vector_1.norm() * vector_2.norm() + TinyReal);
};

/** get the projection of the vector_1 on vector 2,
 *  which is parallel to the vector_2, meaning it is the vector_2 * scalar */
template <typename VecType>
VecType getVectorProjectionOfVector(const VecType &vector_1, const VecType &vector_2)
{
    return vector_1.dot(vector_2) * vector_2 / (vector_2.squaredNorm() + TinyReal);
};

/** generalized formulation for scalar and tensor */
template <typename Datatype>
Real getNorm(const Datatype &variable) { return variable.norm(); };

inline Real getNorm(const Real &variable) { return ABS(variable); };

template <typename Datatype>
Real getSquaredNorm(const Datatype &variable) { return variable.squaredNorm(); };
inline Real getSquaredNorm(const Real &variable) { return variable * variable; };

template <int Dim>
Eigen::Matrix<Real, Dim, Dim> getInverse(const Eigen::Matrix<Real, Dim, Dim> &variable)
{
    return variable.inverse();
};

inline Real getInverse(const Real &variable) { return variable / (variable * variable + TinyReal); };

/** von Mises stress from stress matrix */
Real getVonMisesStressFromMatrix(const Mat2d &sigma);
Real getVonMisesStressFromMatrix(const Mat3d &sigma);

/** principal strain or stress from strain or stress matrix */
Vec2d getPrincipalValuesFromMatrix(const Mat2d &A);
Vec3d getPrincipalValuesFromMatrix(const Mat3d &A);

/** get transformation matrix. */
Real getCrossProduct(const Vec2d &vector_1, const Vec2d &vector_2);
Vec3d getCrossProduct(const Vec3d &vector_1, const Vec3d &vector_2);
/** Modulo operation for Arrayi */
Array2i mod(const Array2i &input, int modulus);
Array3i mod(const Array3i &input, int modulus);

inline Real first_component(const Real &input) { return input; };
template <int Dim1, int Dim2>
Real first_component(const Eigen::Matrix<Real, Dim1, Dim2> &input) { return input(0, 0); };

inline Real component_square(const Real &input) { return input * input; };

template <int Dim1, int Dim2>
Eigen::Matrix<Real, Dim1, Dim2> component_square(const Eigen::Matrix<Real, Dim1, Dim2> &input) { return input.cwiseAbs2(); };

template <typename ComponentFunction, typename... Args>
Real transform_component(const Real &input, const ComponentFunction &function, Args &&...args)
{
    return function(input, std::forward<Args>(args)...);
};

template <int Dim1, int Dim2, typename ComponentFunction, typename... Args>
Eigen::Matrix<Real, Dim1, Dim2> transform_component(
    const Eigen::Matrix<Real, Dim1, Dim2> &input, const ComponentFunction &function, Args &&...args)
{
    Eigen::Matrix<Real, Dim1, Dim2> output;
    for (int i = 0; i < Dim1; ++i)
        for (int j = 0; j < Dim2; ++j)
            output(i, j) = function(input(i, j), std::forward<Args>(args)(i, j)...);
    return output;
};

template <typename ComponentFunction, typename... Args>
void for_each_component(const Real &input, const ComponentFunction &function, Args &&...args)
{
    function(input, std::forward<Args>(args)...);
};

template <int Dim1, int Dim2, typename ComponentFunction, typename... Args>
void for_each_component(const Eigen::Matrix<Real, Dim1, Dim2> &input,
                        const ComponentFunction &function, Args &&...args)
{
    for (int i = 0; i < Dim1; ++i)
        for (int j = 0; j < Dim2; ++j)
            function(input(i, j), std::forward<Args>(args)(i, j)...);
};

inline Vec3d vectorizeTensorSquare(const Vec2d &input)
{
    return Vec3d(input[0] * input[0], input[1] * input[1], input[0] * input[1]);
};

inline Vec6d vectorizeTensorSquare(const Vec3d &input)
{
    return Vec6d(input[0] * input[0], input[1] * input[1], input[2] * input[2],
                 input[0] * input[1], input[1] * input[2], input[2] * input[0]);
};

inline Vec3d vectorizeSymMatrix(const Mat2d &input)
{
    return Vec3d(input(0, 0), input(1, 1), input(0, 1));
};

inline Vec6d vectorizeSymMatrix(const Mat3d &input)
{
    return Vec6d(input(0, 0), input(1, 1), input(2, 2), input(0, 1), input(1, 2), input(2, 0));
};

template <typename DataType>
DataType tensorProduct(const DataType &value1, const Real &value2)
{
    return value1 * value2;
};

template <int N, int M, int O>
Eigen::Matrix<Real, N, M> tensorProduct(const Eigen::Matrix<Real, N, O> &value1,
                                        const Eigen::Matrix<Real, M, O> &value2)
{
    return value1 * value2.transpose();
};

template <typename MatrixType>
MatrixType inverseTikhonov(const MatrixType &input, Real epsilon)
{
    MatrixType input_t = input.transpose();
    return (input_t * input + epsilon * MatrixType::Identity()).inverse() * input_t;
};

inline Mat2d RotationMatrix(const Vec2d &from, const Vec2d &to)
{
    return Eigen::Rotation2D(
               std::atan2(to[1], to[0]) - std::atan2(from[1], from[0]))
        .toRotationMatrix();
};

inline Mat3d RotationMatrix(const Vec3d &from, const Vec3d &to)
{
    return Eigen::Quaternion<Real>::FromTwoVectors(from, to).toRotationMatrix();
};

inline Matd polarRotation(const Matd &F)
{
    Eigen::JacobiSVD<Matd> svd(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Matd R = svd.matrixU() * svd.matrixV().transpose();
    assert(R.determinant() > 0.0);
    return R;
};

inline void polarDecomposition(const Matd &F, Matd &R, Matd &S)
{
    Eigen::JacobiSVD<Matd> svd(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
    const Matd &U = svd.matrixU();
    const Matd &V = svd.matrixV();
    R = U * V.transpose();
    assert(R.determinant() > 0.0);
    S = V * svd.singularValues().asDiagonal() * V.transpose();
}
} // namespace SPH
#endif // VECTOR_FUNCTIONS_H
