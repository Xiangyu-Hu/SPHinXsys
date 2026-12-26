#include "kernel_tabulated_ck.h"

namespace SPH
{
//=================================================================================================//
KernelTabulatedCK::KernelTabulatedCK(Kernel &kernel)
    : kernel_size_(kernel.KernelSize()), factor_W_1D_(kernel.DimensionFactor1D()),
      factor_W_2D_(kernel.DimensionFactor2D()), factor_W_3D_(kernel.DimensionFactor3D()),
      factor_dW_1D_(factor_W_1D_), factor_dW_2D_(factor_W_2D_), factor_dW_3D_(factor_W_3D_),
      factor_d2W_1D_(factor_W_1D_), factor_d2W_2D_(factor_W_2D_), factor_d2W_3D_(factor_W_3D_),
      dq_(kernel_size_ / Real(kernel_resolution_)),
      delta_q_0_((-1.0 * dq_) * (-2.0 * dq_) * (-3.0 * dq_)),
      delta_q_1_(dq_ * (-1.0 * dq_) * (-2.0 * dq_)),
      delta_q_2_((2.0 * dq_) * dq_ * (-1.0 * dq_)),
      delta_q_3_((3.0 * dq_) * (2.0 * dq_) * dq_)
{
    for (int i = 0; i < tabulated_size_; i++)
    {
        w_1d[i] = kernel.W_1D(Real(i - 1) * dq_);
        dw_1d[i] = kernel.dW_1D(Real(i - 1) * dq_);
        d2w_1d[i] = kernel.d2W_1D(Real(i - 1) * dq_);
    }
}
//=================================================================================================//
KernelTabulatedCK::KernelTabulatedCK(Kernel &kernel, Real h_spacing_ratio)
    : KernelTabulatedCK(kernel)
{
    normalizeFactors(kernel, h_spacing_ratio);
}
//=================================================================================================//
void KernelTabulatedCK::normalizeFactors(Kernel &kernel, Real h_spacing_ratio)
{
    Real particle_spacing = kernel.SmoothingLength() / h_spacing_ratio;
    Real cut_off_radius = kernel.CutOffRadius();
    int search_depth = int(cut_off_radius / particle_spacing) + 1;

    Real volume_1d = particle_spacing;
    Real volume_2d = particle_spacing * particle_spacing;
    Real volume_3d = particle_spacing * particle_spacing * particle_spacing;

    // 1d
    Real sigma_1d(0), gama_1d(0);
    for (int i = -search_depth; i <= search_depth; ++i)
    {
        Real particle_location(i * particle_spacing);
        Real distance = ABS(particle_location);
        if (distance < cut_off_radius)
        {
            sigma_1d += kernel.W(distance, particle_location);
            gama_1d += distance * kernel.dW(distance, particle_location);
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
            if (distance < cut_off_radius)
            {
                sigma_2d += kernel.W(distance, particle_location);
                gama_2d += distance * kernel.dW(distance, particle_location);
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
                if (distance < cut_off_radius)
                {
                    sigma_3d += kernel.W(distance, particle_location);
                    gama_3d += distance * kernel.dW(distance, particle_location);
                }
            }
    factor_W_3D_ *= 1.0 / (sigma_3d * volume_3d);
    factor_dW_3D_ *= -3.0 / (gama_3d * volume_3d);
}
//=================================================================================================//
} // namespace SPH
