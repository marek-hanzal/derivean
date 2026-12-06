#pragma once

#include "geomorphology/fn/CascadeBuild.hpp"

#include <span>

namespace derivean::geomorphology::detail {

struct ParentSampler {
    const CascadeParentSource* root{nullptr};
    const CascadeTile* parentTile{nullptr};
    CascadeSurfaceSample sample(geometry::Vec3 unitDir) const noexcept;
};

void prepareTileGeometryAndParent(CascadeTile& tile, CascadeBuildScratch& scratch,
                                  const ParentSampler& sampler,
                                  std::span<const CascadeRiverCrossing> parentCrossings,
                                  core::Workers* workers);

void runCascadeSlopePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers);
void runCascadeFluvialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeCoastalPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeVolcanicPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                            const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeConservePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers);

} // namespace derivean::geomorphology::detail
