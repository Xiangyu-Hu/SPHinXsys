/**
 * @file fzg_typec_rigid_drive.h
 * @brief Prescribed dual-gear spin (+ AverageAcceleration) for Adami wall BC.
 */
#pragma once

#include "base_particles.h"
#include "electromagnetic_ophelie_device_sync.h"

#include <cmath>
#include <vector>

namespace SPH
{
namespace fzg_typec
{

inline Vecd rotateAboutAxis(const Vecd &v, const Vecd &e, Real c, Real s)
{
    return v * c + e.cross(v) * s + e * (e.dot(v) * (Real(1) - c));
}

/** Drive solid particles about fixed axis through center. write_acc writes AverageAcceleration. */
inline void applyRigidSpinDrive(BaseParticles &particles, const StdVec<size_t> &ids, const StdVec<Vecd> &pos0,
                                const StdVec<Vecd> &n0, const Vecd &center, const Vecd &axis, Real theta, Real omega,
                                Real alpha = Real(0), bool write_acc = true, Real vel_scale = Real(1))
{
    using electromagnetics::ophelie::syncVariableToDevice;
    using electromagnetics::ophelie::syncVariableToHost;

    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "Velocity");
    syncVariableToHost<Vecd>(particles, "AverageVelocity");
    syncVariableToHost<Vecd>(particles, "NormalDirection");
    Vecd *acc_ave = nullptr;
    if (write_acc)
    {
        syncVariableToHost<Vecd>(particles, "AverageAcceleration");
        acc_ave = particles.getVariableDataByName<Vecd>("AverageAcceleration");
    }
    Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    Vecd *vel = particles.getVariableDataByName<Vecd>("Velocity");
    Vecd *vel_ave = particles.getVariableDataByName<Vecd>("AverageVelocity");
    Vecd *n_dir = particles.getVariableDataByName<Vecd>("NormalDirection");
    const Vecd e = axis.normalized();
    const Real c = std::cos(theta);
    const Real s = std::sin(theta);
    const Real w_bc = omega * vel_scale;
    const Real a_bc = alpha * vel_scale;
    const Real w2 = w_bc * w_bc;
    for (size_t k = 0; k < ids.size(); ++k)
    {
        const size_t i = ids[k];
        const Vecd rotated = rotateAboutAxis(pos0[i] - center, e, c, s);
        pos[i] = center + rotated;
        const Vecd e_x_r = e.cross(rotated);
        vel[i] = e_x_r * w_bc;
        vel_ave[i] = vel[i];
        n_dir[i] = rotateAboutAxis(n0[i], e, c, s);
        if (acc_ave)
            acc_ave[i] = e_x_r * a_bc + e.cross(e_x_r) * w2;
    }
    syncVariableToDevice<Vecd>(particles, "Position");
    syncVariableToDevice<Vecd>(particles, "Velocity");
    syncVariableToDevice<Vecd>(particles, "AverageVelocity");
    syncVariableToDevice<Vecd>(particles, "NormalDirection");
    if (write_acc)
        syncVariableToDevice<Vecd>(particles, "AverageAcceleration");
}

inline void cacheBodyPose(BaseParticles &particles, StdVec<size_t> &ids, StdVec<Vecd> &pos0, StdVec<Vecd> &n0)
{
    using electromagnetics::ophelie::syncVariableToHost;
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "NormalDirection");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *n = particles.getVariableDataByName<Vecd>("NormalDirection");
    const size_t n_p = particles.TotalRealParticles();
    ids.resize(n_p);
    pos0.resize(n_p);
    n0.resize(n_p);
    for (size_t i = 0; i < n_p; ++i)
    {
        ids[i] = i;
        pos0[i] = pos[i];
        n0[i] = n[i];
    }
}

} // namespace fzg_typec
} // namespace SPH
