#pragma once

namespace derivean::sim {

class Workers;
struct SpherePlanet;

struct SphereWindStep {
    bool moved{};
};

// Transport loose dry sediment downwind via Shao & Lu (2000) initiation and
// Martin & Kok (2017, 2018) excess-stress saltation (credits/aeolian.md).
// When annualClimate is true, uses planet.temperature and planet.precipitation;
// dry intervals without annual climate update the hydrostatic datum and use
// planet.surfaceKelvin with zero rain.
SphereWindStep transportSphereSand(SpherePlanet& planet, double years, bool annualClimate,
                                   Workers* workers = nullptr);

} // namespace derivean::sim
