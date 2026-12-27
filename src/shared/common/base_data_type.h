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
 * @file 	base_data_type.h
 * @brief 	This is the date type definition for SPHinXsys.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef BASE_DATA_TYPE_H
#define BASE_DATA_TYPE_H

#include <cmath>
#include <limits>

#if SPHINXSYS_USE_SYCL
#include <sycl/sycl.hpp>
// 1. Tell Eigen to strictly avoid any heap allocations (essential for GPU code)
#define EIGEN_RUNTIME_NO_MALLOC
#define EIGEN_NO_MALLOC
// 2. Prevent Eigen from generating CPU-specific vector extensions (SSE/AVX) 
//    that the GPU compiler backend cannot parse into SPIR-V.
#define EIGEN_DONT_VECTORIZE
#endif // SPHINXSYS_USE_SYCL

#include <Eigen/Core>

namespace SPH
{
#if SPHINXSYS_USE_SYCL
namespace math = sycl;
#else
namespace math = std;
#endif // SPHINXSYS_USE_SYCL

#if SPHINXSYS_USE_FLOAT
using Real = float;
#if defined(_MSC_VER)
using UnsignedInt = uint32_t;
#else
using UnsignedInt = u_int32_t;
#endif // _MSC_VER
constexpr int UnsignedIntBits = 32;
#else
using Real = double;
using UnsignedInt = size_t;
constexpr int UnsignedIntBits = 64;
#endif // SPHINXSYS_USE_FLOAT

template <typename T>
using StdVec = std::vector<T>;
/** Vector with integers. */
using Array2i = Eigen::Array<int, 2, 1>;
using Array3i = Eigen::Array<int, 3, 1>;
/** Vector with float point number.*/
using Vec2d = Eigen::Matrix<Real, 2, 1>;
using Vec3d = Eigen::Matrix<Real, 3, 1>;
using Vec6d = Eigen::Matrix<Real, 6, 1>;
/** Small 2*2, 3*3, 4*4 and 6*6 matrix with float point number. */
using Mat2d = Eigen::Matrix<Real, 2, 2>;
using Mat3d = Eigen::Matrix<Real, 3, 3>;
using Mat6d = Eigen::Matrix<Real, 6, 6>;

/** More complex matrix with float point number for tensor operations. */
using VecMat2d = Vec3d;
using VecMat3d = Vec6d;
using MatTen2d = Mat3d;
using MatTen3d = Mat6d;
using VecMatGrad2d = Eigen::Matrix<Real, 3, 2>;
using VecMatGrad3d = Eigen::Matrix<Real, 6, 3>;
/** Dynamic matrix*/
using MatXd = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;

/** Unified initialize to zero for all data type. */
template <typename DataType>
struct ZeroData
{
    static inline const DataType value = DataType{};
};

template <typename DataType, int N, int M>
struct ZeroData<Eigen::Matrix<DataType, N, M>>
{
    static inline const Eigen::Matrix<DataType, N, M> value = Eigen::Matrix<DataType, N, M>::Zero();
};

template <>
struct ZeroData<bool>
{
    static inline const bool value = false;
};
template <>
struct ZeroData<Real>
{
    static inline const Real value = Real(0);
};
template <>
struct ZeroData<int>
{
    static inline const int value = 0;
};

template <>
struct ZeroData<UnsignedInt>
{
    static inline const UnsignedInt value = 0;
};

template <typename FirstType, typename SecondType>
struct ZeroData<std::pair<FirstType, SecondType>>
{
    using PairType = std::pair<FirstType, SecondType>;
    static inline const PairType value = PairType(
        ZeroData<FirstType>::value, ZeroData<SecondType>::value);
};

template <typename DataType>
struct IdentityMatrix
{
    static inline const DataType value = DataType::Identity();
};

/** Type trait for data type index. */
template <typename T>
struct DataTypeIndex
{
    static constexpr int value = std::numeric_limits<int>::max();
};
template <>
struct DataTypeIndex<UnsignedInt>
{
    static constexpr int value = 0;
};
template <>
struct DataTypeIndex<int>
{
    static constexpr int value = 1;
};
template <>
struct DataTypeIndex<Real>
{
    static constexpr int value = 2;
};
template <>
struct DataTypeIndex<Vec2d>
{
    static constexpr int value = 3;
};
template <>
struct DataTypeIndex<Mat2d>
{
    static constexpr int value = 4;
};
template <>
struct DataTypeIndex<Vec3d>
{
    static constexpr int value = 5;
};
template <>
struct DataTypeIndex<Mat3d>
{
    static constexpr int value = 6;
};

template <>
struct DataTypeIndex<Vec6d>
{
    static constexpr int value = 7;
};
template <>
struct DataTypeIndex<Mat6d>
{
    static constexpr int value = 8;
};
template <>
struct DataTypeIndex<VecMatGrad2d>
{
    static constexpr int value = 9;
};
template <>
struct DataTypeIndex<VecMatGrad3d>
{
    static constexpr int value = 10;
};
/** Verbal boolean for positive and negative axis directions. */
const int xAxis = 0;
const int yAxis = 1;
const int zAxis = 2;
const bool positiveDirection = true;
const bool negativeDirection = false;
/** Constant parameters. */
constexpr Real Pi = Real(M_PI);
constexpr Real Eps = std::numeric_limits<Real>::epsilon();
#if SPHINXSYS_USE_FLOAT
constexpr Real SqrtEps = Real(1.0e-6);
constexpr Real TinyReal = Real(1.e-12);
#else
constexpr Real SqrtEps = Real(1.0e-8);
constexpr Real TinyReal = Real(2.71051e-20);
#endif // SPHINXSYS_USE_FLOAT
constexpr Real MinReal = std::numeric_limits<Real>::lowest();
constexpr Real MaxReal = std::numeric_limits<Real>::max();
constexpr UnsignedInt MaxUnsignedInt = std::numeric_limits<UnsignedInt>::max();
constexpr int MinInt = std::numeric_limits<int>::lowest();
constexpr int MaxInt = std::numeric_limits<int>::max();
} // namespace SPH
#endif // BASE_DATA_TYPE_H
