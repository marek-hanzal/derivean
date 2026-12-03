#pragma once

#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;

struct LidConductance {
    struct Band {
        double depthM;
        double areaShare;
    };
    std::vector<Band> bands;

    // Area-weighted column conductance before multiplying by conductivity.
    double inverseMetres(double boundaryDepthM) const;
};

LidConductance lidConductance(const SpherePlanet& planet, core::Workers* workers = nullptr);

} // namespace derivean::sim
