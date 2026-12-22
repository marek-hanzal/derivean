#pragma once

#include "column-flexure/schema/TrenchStencilCell.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFlexure {

struct TrenchFlexuralLoadWorkspace {
    std::vector<std::uint32_t> stencilVisitStamp;
    std::uint32_t currentStencilVisitStamp = 0U;
    std::vector<std::uint32_t> stencilQueue;
    std::vector<TrenchStencilCell> stencilEntries;
    std::vector<double> stencilShearWeights;
    std::vector<double> stencilMomentWeights;

    void resize(std::uint32_t cellCount) {
        if (stencilVisitStamp.size() != cellCount) {
            stencilVisitStamp.assign(cellCount, 0U);
            currentStencilVisitStamp = 0U;
        }
    }
};

} // namespace derivean::simulation::columnFlexure
