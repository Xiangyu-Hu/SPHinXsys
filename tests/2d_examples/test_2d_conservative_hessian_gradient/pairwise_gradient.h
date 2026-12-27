/**
 * @file 	pairwise_gradient.h
 * @brief 	Pairwise (conservative) form of LinearGradient and of the Hessian-based gradient, as CK dynamics.
 * @details	See conservative_hessian_gradient.cpp for the formulas and their validation.
 */
#ifndef PAIRWISE_GRADIENT_H
#define PAIRWISE_GRADIENT_H

#include "sphinxsys.h"
#include <cmath>
#include <limits>
#include <string>
#include <utility>
using namespace SPH;
//----------------------------------------------------------------------
//	Weights of the pairwise form. PairwiseWeightMatrices stores C_i and Q_i^T for every particle
//	(second_order = false: C = B, Q = 0, the LinearGradient). PairwiseGradient then computes, in one loop,
//	the gradient from the weights, the conservative gradient, the conservative gradient with the reverse
//	weight not matched to the volumes (a negative control), and Z.
//----------------------------------------------------------------------
template <typename... RelationTypes>
class PairwiseWeightMatrices;

template <typename... Parameters>
class PairwiseWeightMatrices<Inner<Parameters...>> : public Interaction<Inner<Parameters...>>
{
    using BaseDynamicsType = Interaction<Inner<Parameters...>>;

  public:
    PairwiseWeightMatrices(Inner<Parameters...> &inner_relation, const std::string &prefix, bool second_order)
        : BaseDynamicsType(inner_relation), second_order_(second_order),
          dv_B_(this->particles_->template getVariableByName<Matd>("LinearCorrectionMatrix")),
          dv_G_(this->particles_->template getVariableByName<VecMatGrad>("DisplacementMatrixGradient")),
          dv_M_(this->particles_->template getVariableByName<MatTend>("HessianCorrectionMatrix")),
          dv_C_(this->particles_->template registerStateVariable<Matd>(prefix + "WeightC")),
          dv_Qt_(this->particles_->template registerStateVariable<VecMatGrad>(prefix + "WeightQt")){};
    virtual ~PairwiseWeightMatrices(){};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseDynamicsType::InteractKernel(ex_policy, encloser), second_order_(encloser.second_order_),
              Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
              B_(encloser.dv_B_->DelegatedData(ex_policy)), G_(encloser.dv_G_->DelegatedData(ex_policy)),
              M_(encloser.dv_M_->DelegatedData(ex_policy)), C_(encloser.dv_C_->DelegatedData(ex_policy)),
              Qt_(encloser.dv_Qt_->DelegatedData(ex_policy)){};

        void interact(size_t index_i, Real dt = 0.0)
        {
            VecMatGrad T = VecMatGrad::Zero();
            VecMatGrad Qt = VecMatGrad::Zero();
            if (second_order_)
            {
                for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
                {
                    UnsignedInt index_j = this->neighbor_index_[n];
                    const Vecd e = this->e_ij(index_i, index_j);
                    const Vecd r = this->vec_r_ij(index_i, index_j);
                    const Real beta_i = (B_[index_i] * e).dot(r) / (r.squaredNorm() * r.squaredNorm());
                    T += (this->dW_ij(index_i, index_j) * Vol_[index_j] * beta_i) * vectorizeTensorSquare(r) * r.transpose();
                }
                Qt = M_[index_i].transpose() * G_[index_i]; // (G^T M^-1)^T, M_ stores the inverse
            }
            Qt_[index_i] = Qt;
            C_[index_i] = (Matd::Identity() + Qt.transpose() * T) * B_[index_i];
        };

      protected:
        bool second_order_;
        Real *Vol_;
        Matd *B_;
        VecMatGrad *G_;
        MatTend *M_;
        Matd *C_;
        VecMatGrad *Qt_;
    };

  protected:
    bool second_order_;
    DiscreteVariable<Matd> *dv_B_;
    DiscreteVariable<VecMatGrad> *dv_G_;
    DiscreteVariable<MatTend> *dv_M_;
    DiscreteVariable<Matd> *dv_C_;
    DiscreteVariable<VecMatGrad> *dv_Qt_;
};

template <typename... RelationTypes>
class PairwiseGradient;

template <typename... Parameters>
class PairwiseGradient<Inner<Parameters...>> : public Interaction<Inner<Parameters...>>
{
    using BaseDynamicsType = Interaction<Inner<Parameters...>>;

  public:
    PairwiseGradient(Inner<Parameters...> &inner_relation, const std::string &variable_name, const std::string &prefix)
        : BaseDynamicsType(inner_relation),
          dv_variable_(this->particles_->template getVariableByName<Real>(variable_name)),
          dv_B_(this->particles_->template getVariableByName<Matd>("LinearCorrectionMatrix")),
          dv_C_(this->particles_->template getVariableByName<Matd>(prefix + "WeightC")),
          dv_Qt_(this->particles_->template getVariableByName<VecMatGrad>(prefix + "WeightQt")),
          dv_closed_(this->particles_->template registerStateVariable<Vecd>(variable_name + prefix + "Closed")),
          dv_conservative_(this->particles_->template registerStateVariable<Vecd>(variable_name + prefix + "Conservative")),
          dv_unmatched_(this->particles_->template registerStateVariable<Vecd>(variable_name + prefix + "Unmatched")),
          dv_defect_(this->particles_->template registerStateVariable<Vecd>(variable_name + prefix + "Defect")),
          dv_pair_asymmetry_(this->particles_->template registerStateVariable<Real>(variable_name + prefix + "PairAsymmetry")),
          dv_pair_flux_(this->particles_->template registerStateVariable<Real>(variable_name + prefix + "PairFlux")),
          dv_missing_(this->particles_->template registerStateVariable<Real>(variable_name + prefix + "MissingNeighbor")){};
    virtual ~PairwiseGradient(){};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseDynamicsType::InteractKernel(ex_policy, encloser),
              Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
              variable_(encloser.dv_variable_->DelegatedData(ex_policy)),
              B_(encloser.dv_B_->DelegatedData(ex_policy)), C_(encloser.dv_C_->DelegatedData(ex_policy)),
              Qt_(encloser.dv_Qt_->DelegatedData(ex_policy)),
              closed_(encloser.dv_closed_->DelegatedData(ex_policy)),
              conservative_(encloser.dv_conservative_->DelegatedData(ex_policy)),
              unmatched_(encloser.dv_unmatched_->DelegatedData(ex_policy)),
              defect_(encloser.dv_defect_->DelegatedData(ex_policy)),
              pair_asymmetry_(encloser.dv_pair_asymmetry_->DelegatedData(ex_policy)),
              pair_flux_(encloser.dv_pair_flux_->DelegatedData(ex_policy)),
              missing_(encloser.dv_missing_->DelegatedData(ex_policy)){};

        // The weights of the pair (a, b) seen from a: omega_ab and the volume-matched reverse weight
        // omega~_ba = (V_b / V_a) omega_ba, which is built from the data of b.
        std::pair<Vecd, Vecd> pairWeights(UnsignedInt a, UnsignedInt b)
        {
            const Vecd e = this->e_ij(a, b);
            const Vecd r = this->vec_r_ij(a, b);
            const VecMatd S = vectorizeTensorSquare(r);
            const Real inverse_r4 = 1.0 / (r.squaredNorm() * r.squaredNorm());
            const Real beta_a = (B_[a] * e).dot(r) * inverse_r4;
            const Real beta_b = (B_[b] * e).dot(r) * inverse_r4;
            const Real dW_abV_b = this->dW_ij(a, b) * Vol_[b];
            const Vecd omega_ab = -dW_abV_b * (C_[a] * e + beta_a * (Qt_[a].transpose() * S));
            const Vecd omega_ba_matched = dW_abV_b * (C_[b] * e - beta_b * (Qt_[b].transpose() * S));
            return std::make_pair(omega_ab, omega_ba_matched);
        };
        bool isNeighbor(UnsignedInt a, UnsignedInt b)
        {
            for (UnsignedInt n = this->FirstNeighbor(a); n != this->LastNeighbor(a); ++n)
                if (this->neighbor_index_[n] == b)
                    return true;
            return false;
        };

        void interact(size_t index_i, Real dt = 0.0)
        {
            Vecd closed = Vecd::Zero(), conservative = Vecd::Zero(), unmatched = Vecd::Zero(), defect = Vecd::Zero();
            Real pair_asymmetry = 0.0, pair_flux = 0.0, missing = 0.0;
            bool not_finite = false; // a max() would drop a NaN, so it is kept separately
            const Real psi_i = variable_[index_i];
            for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
            {
                UnsignedInt index_j = this->neighbor_index_[n];
                const Real psi_j = variable_[index_j];
                const auto weights_ij = pairWeights(index_i, index_j);
                const Vecd &omega_ij = weights_ij.first;
                const Vecd &omega_ji_matched = weights_ij.second;
                const Vecd omega_ji_raw = (Vol_[index_i] / Vol_[index_j]) * omega_ji_matched;
                closed += omega_ij * (psi_i - psi_j);
                conservative += psi_i * omega_ji_matched - psi_j * omega_ij;
                unmatched += psi_i * omega_ji_raw - psi_j * omega_ij;
                defect += omega_ji_matched - omega_ij;
                // The flux F_ij of the pair (its part of V_i g_i) must be the negative of F_ji, which is computed
                // from j with the roles exchanged; the neighbor list of j must contain i.
                const auto weights_ji = pairWeights(index_j, index_i);
                const Vecd flux_ij = Vol_[index_i] * (psi_i * omega_ji_matched - psi_j * omega_ij);
                const Vecd flux_ji = Vol_[index_j] * (psi_j * weights_ji.second - psi_i * weights_ji.first);
                const Real asymmetry = (flux_ij + flux_ji).norm();
                not_finite = not_finite || !std::isfinite(asymmetry) || !std::isfinite(flux_ij.norm());
                pair_asymmetry = SMAX(pair_asymmetry, asymmetry);
                pair_flux = SMAX(pair_flux, flux_ij.norm());
                missing += isNeighbor(index_j, index_i) ? 0.0 : 1.0;
            }
            closed_[index_i] = closed;
            conservative_[index_i] = conservative;
            unmatched_[index_i] = unmatched;
            defect_[index_i] = defect;
            pair_asymmetry_[index_i] = not_finite ? std::numeric_limits<Real>::quiet_NaN() : pair_asymmetry;
            pair_flux_[index_i] = not_finite ? std::numeric_limits<Real>::quiet_NaN() : pair_flux;
            missing_[index_i] = missing;
        };

      protected:
        Real *Vol_;
        Real *variable_;
        Matd *B_;
        Matd *C_;
        VecMatGrad *Qt_;
        Vecd *closed_;
        Vecd *conservative_;
        Vecd *unmatched_;
        Vecd *defect_;
        Real *pair_asymmetry_;
        Real *pair_flux_;
        Real *missing_;
    };

  protected:
    DiscreteVariable<Real> *dv_variable_;
    DiscreteVariable<Matd> *dv_B_;
    DiscreteVariable<Matd> *dv_C_;
    DiscreteVariable<VecMatGrad> *dv_Qt_;
    DiscreteVariable<Vecd> *dv_closed_;
    DiscreteVariable<Vecd> *dv_conservative_;
    DiscreteVariable<Vecd> *dv_unmatched_;
    DiscreteVariable<Vecd> *dv_defect_;
    DiscreteVariable<Real> *dv_pair_asymmetry_;
    DiscreteVariable<Real> *dv_pair_flux_;
    DiscreteVariable<Real> *dv_missing_;
};

#endif // PAIRWISE_GRADIENT_H
