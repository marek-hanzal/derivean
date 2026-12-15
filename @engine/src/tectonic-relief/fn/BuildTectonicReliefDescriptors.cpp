#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"

#include "tectonic-relief/fn/ConfigureVolcanicDescriptor.hpp"
#include "tectonic-relief/fn/MeasureColumnNeighborhood.hpp"
#include "tectonic-relief/fn/SphericalNoiseField.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::tectonicRelief {
namespace {

using simulation::crustalTectonics::FaultRegime;
using simulation::crustalTectonics::TectonicColumnDiagnostics;

void configureFaultRelief(TectonicColumnDescriptor& descriptor, const TectonicColumnDiagnostics& diagnostic,
                          const glm::dvec3& normalUnit, double solidCrustFactor, double elevationExcessMeters,
                          glm::dvec3& strikeUnit, double& columnUpliftBound, double& columnDepressionBound,
                          bool& hasAnyThrustOverhangs) noexcept {
    descriptor.faultRegime = diagnostic.faultRegime;
    const double stressRatio =
        diagnostic.yieldStressPascals > 0.0
            ? std::clamp(diagnostic.deviatoricStressPascals / diagnostic.yieldStressPascals, 0.0, 1.0)
            : 0.0;
    const double divergenceScale =
        computeLogarithmicRateScale(std::abs(diagnostic.horizontalDivergencePerSecond), 1.0e-18, 4.0);
    const double shearScale = computeLogarithmicRateScale(diagnostic.shearStrainRatePerSecond, 1.0e-18, 4.0);
    const double topographicBoost = std::clamp(std::abs(elevationExcessMeters) / 2500.0, 0.0, 1.0);

    if (diagnostic.faultRegime != FaultRegime::none) {
        const glm::dvec3 diagnosticStrike = toDoubleVector3(diagnostic.faultStrikeDirectionUnit);
        if (glm::length(diagnosticStrike) > 0.25) {
            strikeUnit = projectUnitTangentVector(diagnosticStrike, normalUnit, strikeUnit);
        }
    }

    if (diagnostic.faultRegime == FaultRegime::thrust) {
        descriptor.faultDipRadians =
            diagnostic.faultDipRadians > 0.1 ? diagnostic.faultDipRadians : defaultThrustFaultDipRadians;
        const double compressionExcess = std::clamp(elevationExcessMeters / 2200.0, 0.0, 1.0);
        const double rawIntensity =
            0.42 + 0.26 * stressRatio + 0.20 * divergenceScale + 0.12 * std::max(compressionExcess, topographicBoost);
        descriptor.thrustIntensity = solidCrustFactor * std::clamp(rawIntensity, 0.35, 1.0);
        const double thrustPeak =
            descriptor.thrustIntensity * (maximumThrustMacroAmplitudeMeters + maximumThrustSecondaryAmplitudeMeters +
                                          maximumThrustScarpAmplitudeMeters);
        columnUpliftBound += 1.35 * thrustPeak;
        columnDepressionBound += 1.35 * thrustPeak;
        if (descriptor.thrustIntensity >= minimumThrustOverhangIntensity) {
            hasAnyThrustOverhangs = true;
        }
    } else if (diagnostic.faultRegime == FaultRegime::normal) {
        descriptor.faultDipRadians =
            diagnostic.faultDipRadians > 0.1 ? diagnostic.faultDipRadians : defaultNormalFaultDipRadians;
        const double subsidenceExcess = std::clamp(-elevationExcessMeters / 2200.0, 0.0, 1.0);
        const double rawIntensity =
            0.42 + 0.24 * stressRatio + 0.22 * divergenceScale + 0.12 * std::max(subsidenceExcess, topographicBoost);
        descriptor.riftIntensity = solidCrustFactor * std::clamp(rawIntensity, 0.35, 1.0);
        const double riftPeak =
            descriptor.riftIntensity * (maximumRiftMacroAmplitudeMeters + maximumRiftScarpAmplitudeMeters);
        columnUpliftBound += 1.15 * riftPeak;
        columnDepressionBound += 1.30 * riftPeak;
    } else if (diagnostic.faultRegime == FaultRegime::strikeSlip) {
        descriptor.faultDipRadians =
            diagnostic.faultDipRadians > 0.1 ? diagnostic.faultDipRadians : defaultStrikeSlipFaultDipRadians;
        const double rawIntensity = 0.40 + 0.30 * stressRatio + 0.30 * shearScale;
        descriptor.strikeSlipIntensity = solidCrustFactor * std::clamp(rawIntensity, 0.35, 1.0);
        const double shearPeak = descriptor.strikeSlipIntensity * maximumStrikeSlipAmplitudeMeters;
        columnUpliftBound += 1.2 * shearPeak;
        columnDepressionBound += 1.2 * shearPeak;
    }
}

} // namespace

std::shared_ptr<const PlanetaryTectonicRelief> buildPlanetaryTectonicRelief(
    const world::voronoiSphere::VoronoiSphereGrid& grid, double referenceRadiusMeters,
    std::span<const double> columnElevationsMeters, std::span<const double> columnTemperaturesKelvin,
    std::span<const double> columnIronFractions, std::span<const double> columnLiquidFractions,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface, std::uint64_t detailSeed) {
    const std::uint32_t columnCount = grid.totalCellCount;
    auto relief = std::make_shared<PlanetaryTectonicRelief>();
    relief->planetRadiusMeters = referenceRadiusMeters > 0.0 ? referenceRadiusMeters : grid.planetRadiusMeters;
    relief->detailSeed = detailSeed;
    relief->sourceTectonicRevision = tectonicSurface != nullptr ? tectonicSurface->revision : 0U;
    if (columnCount == 0U || columnElevationsMeters.size() != columnCount || !(relief->planetRadiusMeters > 0.0)) {
        return relief;
    }

    const bool hasTectonicColumns = tectonicSurface != nullptr && tectonicSurface->columns.size() == columnCount;
    relief->columns.resize(columnCount);

    double maximumUpliftMeters = 0.0;
    double maximumDepressionMeters = 0.0;
    bool hasAnyActiveRelief = false;
    bool hasAnyThrustOverhangs = false;
    bool hasAnyActiveVolcanoes = false;

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const glm::dvec3 normalUnit = glm::normalize(toDoubleVector3(grid.cellDirections[columnIndex]));
        const glm::dvec3 eastUnit = toDoubleVector3(grid.cellEastTangents[columnIndex]);
        const glm::dvec3 northUnit = toDoubleVector3(grid.cellNorthTangents[columnIndex]);
        const ColumnNeighborhoodMetrics neighborhood = measureColumnNeighborhood(
            grid, columnIndex, relief->planetRadiusMeters, columnElevationsMeters, columnTemperaturesKelvin);

        const double elevationExcessMeters =
            columnElevationsMeters[columnIndex] - neighborhood.neighborMeanElevationMeters;
        const double temperatureKelvin =
            columnIndex < columnTemperaturesKelvin.size() ? columnTemperaturesKelvin[columnIndex] : 0.0;
        const double ironFraction =
            columnIndex < columnIronFractions.size() ? std::clamp(columnIronFractions[columnIndex], 0.0, 1.0) : 0.0;
        const double liquidFraction =
            columnIndex < columnLiquidFractions.size() ? std::clamp(columnLiquidFractions[columnIndex], 0.0, 1.0) : 0.0;

        // Smoothly attenuate solidified-crust landforms to strictly zero on active molten magma oceans.
        const double moltenBlend =
            evaluateSmoothstepUnit((liquidFraction - minimumMoltenAttenuationLiquidFraction) /
                                   (maximumMoltenAttenuationLiquidFraction - minimumMoltenAttenuationLiquidFraction));
        const double solidCrustFactor = 1.0 - moltenBlend;

        TectonicColumnDescriptor descriptor{};
        descriptor.columnDirectionUnit = normalUnit;
        descriptor.basaltCompositionFactor = std::clamp(ironFraction * 3.0 + 0.25, 0.0, 1.0);

        const double deterministicAngle =
            2.0 * std::numbers::pi * hashColumnUnitFraction(detailSeed, columnIndex, 0x101ULL);
        const glm::dvec3 deterministicTangent = projectUnitTangentVector(
            std::cos(deterministicAngle) * eastUnit + std::sin(deterministicAngle) * northUnit, normalUnit, eastUnit);
        glm::dvec3 strikeUnit = deterministicTangent;
        if (neighborhood.elevationSlopeMagnitude > 1.0e-5) {
            strikeUnit = projectUnitTangentVector(glm::cross(normalUnit, neighborhood.elevationGradientTangent),
                                                  normalUnit, deterministicTangent);
        }

        double columnUpliftBound = 0.0;
        double columnDepressionBound = 0.0;
        if (solidCrustFactor > 1.0e-3) {
            const double slopeGain = 1.0 + 0.45 * std::clamp(neighborhood.elevationSlopeMagnitude * 80.0, 0.0, 1.0);
            const double compositionGain = 0.88 + 0.24 * (1.0 - descriptor.basaltCompositionFactor);
            descriptor.solidCrustDuneAmplitudeMeters =
                baseSolidCrustDuneAmplitudeMeters * solidCrustFactor * slopeGain * compositionGain;
            const double regionalSwellBound =
                baseSolidRegionalSwellAmplitudeMeters * solidCrustFactor * slopeGain * compositionGain;
            columnUpliftBound += regionalSwellBound + 1.35 * descriptor.solidCrustDuneAmplitudeMeters;
            columnDepressionBound += regionalSwellBound + 1.35 * descriptor.solidCrustDuneAmplitudeMeters;
        }

        if (hasTectonicColumns) {
            const auto& diagnostic = tectonicSurface->columns[columnIndex];
            if (solidCrustFactor > 0.05) {
                configureFaultRelief(descriptor, diagnostic, normalUnit, solidCrustFactor, elevationExcessMeters,
                                     strikeUnit, columnUpliftBound, columnDepressionBound, hasAnyThrustOverhangs);
            }
            const double volcanicCrustFactor = 1.0 - evaluateSmoothstepUnit((liquidFraction - 0.35) / 0.25);
            if (volcanicCrustFactor > 0.05) {
                configureVolcanicEdificeDescriptor(
                    descriptor, diagnostic, neighborhood, columnIndex, relief->planetRadiusMeters, normalUnit, eastUnit,
                    northUnit, columnElevationsMeters[columnIndex], temperatureKelvin, volcanicCrustFactor, detailSeed,
                    columnUpliftBound, columnDepressionBound, hasAnyActiveVolcanoes);
            }
        }

        // Preserve fossil mountain chains and ancient rifts on mature planets even between active fault ticks.
        if (descriptor.faultRegime == FaultRegime::none && solidCrustFactor > 0.25 &&
            std::abs(elevationExcessMeters) > 380.0) {
            const double normalizedExcess = std::clamp((std::abs(elevationExcessMeters) - 380.0) / 2200.0, 0.0, 1.0);
            descriptor.relictReliefIntensity =
                solidCrustFactor * (elevationExcessMeters > 0.0 ? normalizedExcess : -normalizedExcess);
            descriptor.faultDipRadians =
                elevationExcessMeters > 0.0 ? defaultThrustFaultDipRadians : defaultNormalFaultDipRadians;
            const double relictBound = std::abs(descriptor.relictReliefIntensity) *
                                       (elevationExcessMeters > 0.0 ? maximumRelictHighlandAmplitudeMeters
                                                                    : maximumRelictBasinAmplitudeMeters);
            columnUpliftBound += 1.2 * relictBound;
            columnDepressionBound += 1.2 * relictBound;
        }

        descriptor.strikeDirectionUnit = strikeUnit;
        descriptor.dipDirectionUnit =
            projectUnitTangentVector(glm::cross(normalUnit, strikeUnit), normalUnit, eastUnit);
        if (!(descriptor.faultDipRadians > 0.0)) {
            descriptor.faultDipRadians = defaultThrustFaultDipRadians;
        }
        descriptor.faultDipTangent = std::tan(std::clamp(descriptor.faultDipRadians, 0.15, 1.48));

        if (columnUpliftBound > 0.05 || columnDepressionBound > 0.05) {
            hasAnyActiveRelief = true;
        }
        maximumUpliftMeters = std::max(maximumUpliftMeters, columnUpliftBound);
        maximumDepressionMeters = std::max(maximumDepressionMeters, columnDepressionBound);
        relief->columns[columnIndex] = descriptor;
    }

    relief->maximumUpliftMeters = maximumUpliftMeters;
    relief->maximumDepressionMeters = maximumDepressionMeters;
    relief->hasActiveRelief = hasAnyActiveRelief;
    relief->hasThrustOverhangs = hasAnyThrustOverhangs;
    relief->hasActiveVolcanoes = hasAnyActiveVolcanoes;
    return relief;
}

} // namespace derivean::engine::tectonicRelief
