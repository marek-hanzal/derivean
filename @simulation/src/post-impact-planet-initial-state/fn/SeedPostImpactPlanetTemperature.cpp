#include "post-impact-planet-initial-state/fn/SeedPostImpactPlanetTemperature.hpp"

#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::postImpact {

std::array<double, postImpactPlanetRegionCount> seedPostImpactPlanetTemperature(const sphere::VoronoiSphereGrid& grid,
                                                                                std::uint64_t seed) noexcept {
    const double impactLongitudeRadians = std::numbers::pi * math::sampleDeterministicSignedUnit(seed, 0U);
    const math::Vector3Double impactDirection{std::cos(impactLongitudeRadians), 0.0, -std::sin(impactLongitudeRadians)};
    std::array<double, postImpactPlanetRegionCount> offsets{};
    double weightedSum = 0.0;
    for (std::size_t region = 0; region < offsets.size(); ++region) {
        offsets[region] = math::computeDotProduct(impactDirection, grid.cellDirections[region]);
        weightedSum += offsets[region] * grid.cellAreasSquareMeters[region];
    }
    const double weightedMean = weightedSum / grid.totalSurfaceAreaSquareMeters;
    // At every mantle depth the perturbation redistributes heat with zero area-weighted mean.
    for (auto& offset : offsets) {
        offset = 0.5 * initialImpactHemisphericContrastKelvin * (offset - weightedMean);
    }
    return offsets;
}

bool applyPostImpactColumnTemperatureOffset(PostImpactPlanetColumn& column,
                                            const mixtureCooling::MixtureEnthalpyTable& table,
                                            double surfaceOffsetKelvin) noexcept {
    if (surfaceOffsetKelvin == 0.0) {
        return true;
    }
    constexpr double mantleDepth = surfaceRadiusMeters - coreRadiusMeters;
    for (auto& shell : column.shells) {
        if (shell.midpointDepthMeters >= mantleDepth) {
            break;
        }
        const auto masses = mixtureCooling::mixtureConstituentMasses(shell.constituentsPerSquareMeter);
        const double offset = surfaceOffsetKelvin * (1.0 - shell.midpointDepthMeters / mantleDepth);
        // The entire range is liquid. The shared silicate heat capacity is constant in this phase.
        const double enthalpy =
            shell.initialEnthalpyJoulesPerSquareMeter + masses[0] * mantleSpecificHeatJoulesPerKilogramKelvin * offset;
        const auto& localTable = shell.localEnthalpyTable ? *shell.localEnthalpyTable : table;
        const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(localTable, masses, enthalpy,
                                                                            shell.equilibrium.upperEnthalpyKnotIndex);
        if (!equilibrium) {
            return false;
        }
        shell.initialEnthalpyJoulesPerSquareMeter = enthalpy;
        shell.equilibrium = *equilibrium;
    }
    return true;
}

} // namespace derivean::simulation::postImpact
