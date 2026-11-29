#pragma once

#include "game/type/Frame.hpp"
#include "sphere/fn/SphereQuery.hpp"

#include <optional>
#include <string>

namespace derivean {

struct GeologyReport {
    Material material{Material::Air};
    std::string materialName;
    std::string lithologyClass;
    std::string bedrockName;
    std::string tectonicRegime;
    std::string whyHere;
    double latDeg{};
    double lonDeg{};
    double elevationAslM{};
    double slopeDeg{};
    double geothermCPerKm{};
    double digFloorM{};
    double plateSpeedCmYr{};
    double planetAgeMa{};
    bool hasOcean{true};
    bool nearArch{};
    bool aimedAtVoxel{};
};

// Pure geological provenance query explaining why the aimed or underfoot material exists at this point.
GeologyReport explainPointGeology(const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor,
                                  Position localPoint, std::optional<Target> target = std::nullopt,
                                  Material underfootMaterial = Material::Air);
GeologyReport explainPointGeology(const sim::SphereWorld& world, const sim::TangentAnchor& anchor,
                                  Position localPoint, std::optional<Target> target = std::nullopt,
                                  Material underfootMaterial = Material::Air);

} // namespace derivean
