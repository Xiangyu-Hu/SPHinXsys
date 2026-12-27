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
 * @file 	multi_polygon_shape.h
 * @brief 	Here, we define the 2D geometric algorithms. they are based on the boost library.
 * @details 	The idea is to define complex geometry based on shapes, usually
 * 			multi-polygon using boost library. we propose only very simple combination
 * 			that the region is composed of shapes without intersection.
 * 			That is, the shapes are those contain each other or without overlap.
 * 			This strict requirement suggests that complex shapes should be finished
 * 			already in modeling using related binary operations before it is included.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef MULTI_POLYGON_SHAPE_H
#define MULTI_POLYGON_SHAPE_H

#ifdef __linux__
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif

#include <boost/geometry.hpp>
#include <boost/geometry/geometries/adapted/boost_tuple.hpp>
#include <boost/geometry/geometries/point_xy.hpp>
#include <boost/geometry/geometries/polygon.hpp>
#include <boost/geometry/strategies/transform.hpp>
#include <boost/geometry/strategies/transform/matrix_transformers.hpp>

#ifdef __linux__
#pragma GCC diagnostic pop
#endif

#include "base_geometry.h"
#include "data_type.h"

#include <fstream>
#include <iostream>
#include <string>

BOOST_GEOMETRY_REGISTER_BOOST_TUPLE_CS(cs::cartesian)

namespace bg = boost::geometry;

namespace SPH
{
class Kernel;

typedef bg::model::d2::point_xy<Real> boost_point;
typedef bg::model::polygon<boost_point> boost_poly;
typedef bg::model::multi_polygon<boost_poly> boost_multi_poly;
typedef bg::model::referring_segment<boost_point> boost_seg;
typedef bg::model::ring<boost_point> boost_ring;

using NPoint = std::array<double, 2>;
using NRings = std::vector<std::vector<NPoint>>;

/**
 * @class MultiPolygon
 * @brief used to define a closed region
 */
class MultiPolygon
{
  public:
    MultiPolygon(){};
    explicit MultiPolygon(const std::vector<Vecd> &points);
    explicit MultiPolygon(const Vecd &center, Real radius, int resolution);
    const boost_multi_poly &getBoostMultiPoly() const { return multi_poly_; };

    BoundingBoxd findBounds();
    bool checkContain(const Vecd &pnt, bool BOUNDARY_INCLUDED = true);
    Vecd findClosestPoint(const Vecd &probe_point);

    void addMultiPolygon(const MultiPolygon &multi_polygon, GeometricOps op);
    void addBoostMultiPoly(boost_multi_poly &boost_multi_poly, GeometricOps op);
    void addPolygon(const std::vector<Vecd> &points, GeometricOps op);
    void addBox(const Transform transform, const Vecd &halfsize, GeometricOps op);
    void addBox(const BoundingBox2d &bounding_box, GeometricOps op);
    void addContainerBox(const BoundingBox2d &bounding_box, Real thickness, GeometricOps op);
    void addCircle(const Vecd &center, Real radius, int resolution, GeometricOps op);
    void addTriangle(const Transform &transform, const Vecd &half_size, GeometricOps op);
    void addPolygonFromFile(std::string file_name, GeometricOps op, Vecd translation = Vecd::Zero(), Real scale_factor = 1.0);

  protected:
    boost_multi_poly multi_poly_;
    boost_multi_poly MultiPolygonByBooleanOps(boost_multi_poly multi_poly_in,
                                              boost_multi_poly multi_poly_op,
                                              GeometricOps boolean_op);
};

/**
 * @class MultiPolygonShape
 * @brief A shape whose geometry is defined by a multi polygon.
 */
class MultiPolygonShape : public Shape
{

  public:
    /** Default constructor. */
    explicit MultiPolygonShape(const std::string &shape_name) : Shape(shape_name){};
    explicit MultiPolygonShape(const MultiPolygon &multi_polygon, const std::string &shape_name = "MultiPolygonShape")
        : Shape(shape_name), multi_polygon_(multi_polygon){};
    virtual ~MultiPolygonShape(){};

    virtual bool isValid() override;
    virtual bool checkContain(const Vecd &probe_point, bool BOUNDARY_INCLUDED = true) override;
    virtual Vecd findClosestPoint(const Vecd &probe_point) override;
    virtual BoundingBoxd findBounds() override;
    const MultiPolygon &getMultiPolygon() const { return multi_polygon_; }
    void writeMultiPolygonShapeToVtp(Real scaling_factor = 1.0, const std::string &file_path = "");

  protected:
    MultiPolygon multi_polygon_;
};
} // namespace SPH

#endif // MULTI_POLYGON_SHAPE_H