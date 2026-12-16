/**
 * @file gpu_paper_diffusion_transfer_from.h
 * @brief GPU-paper overlay: Contact heat-flux variables named TransferFrom{ContactBody}.
 * @note Lives under extra_src — does not modify src/ diffusion_dynamics_ck.*.
 *
 * Stock library registers TransferWith{SourceBody} for every Contact, so Internal and
 * External Robin contacts collide on one variable. Paper A3 needs classic
 * Phi{species}TransferFrom{ContactBody} names for separate heat-flux metrics.
 *
 * Usage: append GpuPaperTransferFromNaming to the Contact<> parameter pack, e.g.
 *   Contact<InteractionOnly, Robin<Diff>, NoKernelCorrectionCK, GpuPaperTransferFromNaming>
 */
#ifndef SPHINXSYS_GPU_PAPER_DIFFUSION_TRANSFER_FROM_H
#define SPHINXSYS_GPU_PAPER_DIFFUSION_TRANSFER_FROM_H

#include "diffusion_dynamics_ck.h"

namespace SPH
{
/** Marker parameter for Contact<>: use TransferFrom{ContactBody} naming. */
struct GpuPaperTransferFromNaming
{
};

template <class DiffusionType, template <typename...> class BoundaryType, class KernelCorrectionType>
class DiffusionRelaxationCK<
    Contact<InteractionOnly, BoundaryType<DiffusionType>, KernelCorrectionType, GpuPaperTransferFromNaming>>
    : public DiffusionRelaxationCK<
          Contact<InteractionOnly, BoundaryType<DiffusionType>, KernelCorrectionType>>
{
    using StockContact = DiffusionRelaxationCK<
        Contact<InteractionOnly, BoundaryType<DiffusionType>, KernelCorrectionType>>;

  public:
    template <typename... Args>
    explicit DiffusionRelaxationCK(Args &&...args)
        : StockContact(std::forward<Args>(args)...)
    {
        // Stock ctor already registered TransferWith{SourceBody}; re-point for paper metrics.
        this->contact_dv_transfer_ = this->registerSpecies(
            this->particles_, this->species_names_,
            "TransferFrom" + this->contact_particles_->getSPHBody().Name());
    }

    using typename StockContact::InteractKernel;
};
} // namespace SPH

#endif // SPHINXSYS_GPU_PAPER_DIFFUSION_TRANSFER_FROM_H
