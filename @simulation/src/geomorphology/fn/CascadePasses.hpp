#pragma once

#include "geomorphology/fn/CascadeBuild.hpp"

namespace derivean::geomorphology::detail {

void runCascadeSlopePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers);
void runCascadeReliefPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                          const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeFluvialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeGlacialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeCoastalPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeVolcanicPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                            const CascadeBuildOptions& options, core::Workers* workers);
void runCascadeConservePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers);

} // namespace derivean::geomorphology::detail
