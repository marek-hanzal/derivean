#pragma once

#include "sphere/fn/CloudColumn.hpp"
#include "sphere/fn/CloudRadiation.hpp"
#include "sphere/fn/MarineCloud.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/type/GeologicalCloud.hpp"

#include <array>

namespace derivean::sim {

struct PlanetClouds {
    struct Band {
        CloudColumn deep;
        double deepCover{};
        PreparedCloudOptics deepOptics{};
        MarineCloud marine;
        PreparedCloudOptics marineOptics{};
        double seaKelvin{};
    };
    std::array<Band, CloudLatitudeBands> bands{};
    GeologicalCloud stock{};
};

struct PlanetRadiativeState {
    double bondAlbedo{};
    double absorbedWm2{};
    double skinKelvin{};
    double outgoingWm2{};
    double cloudAbsorptionDelta{};
    double cloudLongwaveWm2{};
};

// Controlled intercomparison radiative override (e.g. CHILI Protocol v1.0, Lichtenberg
// et al. 2026, DOI 10.3847/PSJ/ae593b: fixed Bond albedo 0.10 with cloud radiative
// effects disabled). Inactive by default during normal planetary simulation.
struct RadiativeBenchmarkOverride {
    double fixedBondAlbedo{-1.0}; // >= 0 overrides planetary Bond albedo in [0, 1]
    bool disableClouds{false};    // true disables cloud SW/LW radiative effects
};

class ScopedRadiativeOverride {
public:
    explicit ScopedRadiativeOverride(RadiativeBenchmarkOverride next);
    ~ScopedRadiativeOverride();
    ScopedRadiativeOverride(const ScopedRadiativeOverride&) = delete;
    ScopedRadiativeOverride& operator=(const ScopedRadiativeOverride&) = delete;

private:
    RadiativeBenchmarkOverride previous_;
};

// Prepare deep convective (Ackerman & Marley 2001) and marine stratocumulus
// (Wood & Bretherton 2006) cloud decks once per thermal step, outside the
// surface-temperature root solver.
PlanetClouds preparePlanetClouds(const PlanetHeatContext& context, DryGasColumn dry,
                                 double vaporKgM2, double surfaceKelvin,
                                 double incidentWm2, double interiorWm2,
                                 bool hasCondensableWater);

// Evaluate coupled shortwave absorption (ShortwaveAtmosphere + Heng 37-band SW cloud
// reflection) and longwave emission (clear-sky OLR + Stephens broadband IR cloud delta)
// for a candidate surface temperature inside the thermal solver.
PlanetRadiativeState evaluatePlanetRadiation(const PlanetHeatContext& context, const PlanetClouds& clouds,
                                             DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                             double surfaceKelvin, double incidentWm2,
                                             bool hasCondensableWater);

// Blend two bracket-endpoint cloud decks continuously while evaluating clear-sky
// shortwaveAtmosphere and planetLongwave strictly once per root-solver iteration.
PlanetRadiativeState evaluatePlanetRadiationBlended(const PlanetHeatContext& context,
                                                    const PlanetClouds& cloudsLo,
                                                    const PlanetClouds& cloudsHi, double blendWeight,
                                                    DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                                    double surfaceKelvin, double incidentWm2,
                                                    bool hasCondensableWater);

} // namespace derivean::sim
