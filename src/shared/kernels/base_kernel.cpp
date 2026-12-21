#include "base_kernel.h"

namespace SPH
{
//=================================================================================================//
Kernel::Kernel(Real h, Real kernel_size, Real truncation, const std::string &name)
    : kernel_name_(name), h_(h), inv_h_(1.0 / h), kernel_size_(kernel_size),
      truncation_(truncation), rc_ref_(truncation * h), rc_ref_sqr_(rc_ref_ * rc_ref_),
      h_factor_W_1D_(std::bind(&Kernel::factorW1D, this, _1)),
      h_factor_W_2D_(std::bind(&Kernel::factorW2D, this, _1)),
      h_factor_W_3D_(std::bind(&Kernel::factorW3D, this, _1)),
      h_factor_dW_1D_(std::bind(&Kernel::factordW1D, this, _1)),
      h_factor_dW_2D_(std::bind(&Kernel::factordW2D, this, _1)),
      h_factor_dW_3D_(std::bind(&Kernel::factordW3D, this, _1)),
      h_factor_d2W_1D_(std::bind(&Kernel::factord2W1D, this, _1)),
      h_factor_d2W_2D_(std::bind(&Kernel::factord2W2D, this, _1)),
      h_factor_d2W_3D_(std::bind(&Kernel::factord2W3D, this, _1)) {};
//=================================================================================================//
void Kernel::setDerivativeParameters()
{
    factor_dW_1D_ = inv_h_ * factor_W_1D_;
    factor_dW_2D_ = inv_h_ * factor_W_2D_;
    factor_dW_3D_ = inv_h_ * factor_W_3D_;
    factor_d2W_1D_ = inv_h_ * factor_dW_1D_;
    factor_d2W_2D_ = inv_h_ * factor_dW_2D_;
    factor_d2W_3D_ = inv_h_ * factor_dW_3D_;
}
//=================================================================================================//
void Kernel::resetSmoothingLength(Real h)
{
    Real ratio = h_ / h;
    h_ /= ratio;
    inv_h_ *= ratio;
    rc_ref_ /= ratio;
    rc_ref_sqr_ /= ratio * ratio;

    factor_W_1D_ *= ratio;
    factor_W_2D_ *= ratio * ratio;
    factor_W_3D_ *= ratio * ratio * ratio;

    setDerivativeParameters();
}
//=================================================================================================//
Real Kernel::W(const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_W_1D_ * W_1D(q);
}
//=================================================================================================//
Real Kernel::W(const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_W_2D_ * W_2D(q);
}
//=================================================================================================//
Real Kernel::W(const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_W_3D_ * W_3D(q);
}
//=================================================================================================//
Real Kernel::dW(const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_dW_1D_ * dW_1D(q);
}
//=================================================================================================//
Real Kernel::dW(const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_dW_2D_ * dW_2D(q);
}
//=================================================================================================//
Real Kernel::dW(const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_dW_3D_ * dW_3D(q);
}
//=================================================================================================//
Real Kernel::d2W(const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_d2W_1D_ * d2W_1D(q);
}
//=================================================================================================//
Real Kernel::d2W(const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_d2W_2D_ * d2W_2D(q);
}
//=================================================================================================//
Real Kernel::d2W(const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_;
    return factor_d2W_3D_ * d2W_3D(q);
}
//=================================================================================================//
Real Kernel::W(const Real &h_ratio, const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_W_1D_ * W_1D(q) * h_factor_W_1D_(h_ratio);
}
//=================================================================================================//
Real Kernel::W(const Real &h_ratio, const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_W_2D_ * W_2D(q) * h_factor_W_2D_(h_ratio);
}
//=================================================================================================//
Real Kernel::W(const Real &h_ratio, const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_W_3D_ * W_3D(q) * h_factor_W_3D_(h_ratio);
}
//=================================================================================================//
Real Kernel::W0(const Real &h_ratio, const Real &point_i) const
{
    return factor_W_1D_ * h_factor_W_1D_(h_ratio);
};
//=================================================================================================//
Real Kernel::W0(const Real &h_ratio, const Vec2d &point_i) const
{
    return factor_W_2D_ * h_factor_W_2D_(h_ratio);
};
//=================================================================================================//
Real Kernel::W0(const Real &h_ratio, const Vec3d &point_i) const
{
    return factor_W_3D_ * h_factor_W_3D_(h_ratio);
};
//=================================================================================================//
Real Kernel::dW(const Real &h_ratio, const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_dW_1D_ * dW_1D(q) * h_factor_dW_1D_(h_ratio);
}
//=================================================================================================//
Real Kernel::dW(const Real &h_ratio, const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_dW_2D_ * dW_2D(q) * h_factor_dW_2D_(h_ratio);
}
//=================================================================================================//
Real Kernel::dW(const Real &h_ratio, const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_dW_3D_ * dW_3D(q) * h_factor_dW_3D_(h_ratio);
}
//=================================================================================================//
Real Kernel::d2W(const Real &h_ratio, const Real &r_ij, const Real &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_d2W_1D_ * d2W_1D(q) * h_factor_d2W_1D_(h_ratio);
}
//=================================================================================================//
Real Kernel::d2W(const Real &h_ratio, const Real &r_ij, const Vec2d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_d2W_2D_ * d2W_2D(q) * h_factor_d2W_2D_(h_ratio);
}
//=================================================================================================//
Real Kernel::d2W(const Real &h_ratio, const Real &r_ij, const Vec3d &displacement) const
{
    Real q = r_ij * inv_h_ * h_ratio;
    return factor_d2W_3D_ * d2W_3D(q) * h_factor_d2W_3D_(h_ratio);
}
//=================================================================================================//
void Kernel::reduceOnce()
{
    factor_W_3D_ = factor_W_2D_;
    factor_W_2D_ = factor_W_1D_;
    factor_W_1D_ = 0.0;
    setDerivativeParameters();

    h_factor_W_3D_ = std::bind(&Kernel::factorW2D, this, _1);
    h_factor_W_2D_ = std::bind(&Kernel::factorW1D, this, _1);
    h_factor_dW_3D_ = std::bind(&Kernel::factordW2D, this, _1);
    h_factor_dW_2D_ = std::bind(&Kernel::factordW1D, this, _1);
    h_factor_d2W_3D_ = std::bind(&Kernel::factord2W2D, this, _1);
    h_factor_d2W_2D_ = std::bind(&Kernel::factord2W1D, this, _1);
}
//=================================================================================================//
void Kernel::reduceTwice()
{
    factor_W_3D_ = factor_W_1D_;
    factor_W_2D_ = 0.0;
    factor_W_1D_ = 0.0;
    setDerivativeParameters();

    h_factor_W_3D_ = std::bind(&Kernel::factorW1D, this, _1);
    h_factor_dW_3D_ = std::bind(&Kernel::factordW1D, this, _1);
    h_factor_d2W_3D_ = std::bind(&Kernel::factord2W1D, this, _1);
}
//=================================================================================================//
void Kernel::normalizeFactors(Real h_spacing_ratio)
{
    Real particle_spacing = h_ / h_spacing_ratio;
    int search_depth = int(rc_ref_ / particle_spacing) + 1;

    Real volume_1d = particle_spacing;
    Real volume_2d = particle_spacing * particle_spacing;
    Real volume_3d = particle_spacing * particle_spacing * particle_spacing;

    // 1d
    Real sigma_1d(0), gama_1d(0);
    for (int i = -search_depth; i <= search_depth; ++i)
    {
        Real particle_location(i * particle_spacing);
        Real distance = ABS(particle_location);
        if (distance < rc_ref_)
        {
            sigma_1d += W(distance, particle_location);
            gama_1d += distance * dW(distance, particle_location);
        }
    }
    factor_W_1D_ *= 1.0 / (sigma_1d * volume_1d);
    factor_dW_1D_ *= -1.0 / (gama_1d * volume_1d);

    // 2d
    Real sigma_2d(0), gama_2d(0);
    for (int j = -search_depth; j <= search_depth; ++j)
        for (int i = -search_depth; i <= search_depth; ++i)
        {
            Vec2d particle_location(i * particle_spacing, j * particle_spacing);
            Real distance = particle_location.norm();
            if (distance < rc_ref_)
            {
                sigma_2d += W(distance, particle_location);
                gama_2d += distance * dW(distance, particle_location);
            }
        }
    factor_W_2D_ *= 1.0 / (sigma_2d * volume_2d);
    factor_dW_2D_ *= -2.0 / (gama_2d * volume_2d);

    // 3d
    Real sigma_3d(0), gama_3d(0);
    for (int k = -search_depth; k <= search_depth; ++k)
        for (int j = -search_depth; j <= search_depth; ++j)
            for (int i = -search_depth; i <= search_depth; ++i)
            {
                Vec3d particle_location(
                    i * particle_spacing, j * particle_spacing, k * particle_spacing);
                Real distance = particle_location.norm();
                if (distance < rc_ref_)
                {
                    sigma_3d += W(distance, particle_location);
                    gama_3d += distance * dW(distance, particle_location);
                }
            }
    factor_W_3D_ *= 1.0 / (sigma_3d * volume_3d);
    factor_dW_3D_ *= -3.0 / (gama_3d * volume_3d);
}
//=================================================================================================//
} // namespace SPH
