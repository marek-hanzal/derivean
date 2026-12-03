#pragma once

#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::rheology {

struct LidConductance {
    struct Band {
        double depthM;
        double areaShare;
    };
    std::vector<Band> bands;

    // Area-weighted column conductance before multiplying by conductivity.
    double inverseMetres(double boundaryDepthM) const;
};

LidConductance lidConductance(const grid::IcoGrid* grid,
                              std::span<const float> solidLidM,
                              double fallbackDepthM,
                              core::Workers* workers = nullptr);

} // namespace derivean::rheology
