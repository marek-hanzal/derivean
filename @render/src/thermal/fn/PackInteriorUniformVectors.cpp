#include "thermal/fn/PackInteriorUniformVectors.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace derivean::render::simulation {

namespace {

float truncateFloatMantissaTo12Bits(double value) noexcept {
    const float singleValue = static_cast<float>(value);
    std::uint32_t bits = 0U;
    std::memcpy(&bits, &singleValue, sizeof(bits));
    bits &= 0xFFFFF000U;
    float truncated = 0.0f;
    std::memcpy(&truncated, &bits, sizeof(truncated));
    return truncated;
}

} // namespace

void packInteriorUniformVectors(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    double startElapsedSeconds,
    double deltaSeconds,
    glm::vec4& outReservoirParameters,
    glm::vec4& outCrustParameters,
    glm::vec4& outConvectionParameters,
    glm::vec4& outPlumeParameters,
    glm::vec4& outTwoLayerParameters,
    glm::vec4& outRayleighBenardParameters,
    glm::vec4& outInverseHeatCapacitySplit,
    glm::vec4& outRayleighPhysicsParameters,
    glm::vec4& outDifferentiationDensityParameters,
    glm::vec4& outDifferentiationRateParameters,
    glm::vec4& outIsostasyParameters,
    glm::vec4& outIsostasyBoundsParameters,
    float& outInitialMantleSourceMassLow
) noexcept {
    const auto& interior = planetConfiguration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        derivean::simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interior);
    const double activeUpperFraction =
        derivean::simulation::interior::computeActiveUpperMantleHeatCapacityFraction(interior);
    const double activeUpperHeatCapacity = mantleArealHeatCapacity * activeUpperFraction;
    const double invActiveUpperHeatCapacity =
        (activeUpperHeatCapacity > 0.0) ? (1.0 / activeUpperHeatCapacity) : 0.0;
    const float invHigh = truncateFloatMantissaTo12Bits(invActiveUpperHeatCapacity);
    const float invMid = truncateFloatMantissaTo12Bits(invActiveUpperHeatCapacity - static_cast<double>(invHigh));
    const float invLow = static_cast<float>(
        invActiveUpperHeatCapacity - static_cast<double>(invHigh) - static_cast<double>(invMid)
    );
    const double upperReferenceTempKelvin =
        derivean::simulation::interior::computeUpperMantleInitialReferenceTemperatureKelvin(interior);
    const bool twoLayerActive = activeProcessToggles.enableTwoLayerMantleConvection;
    const double startAgeSeconds =
        planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds + startElapsedSeconds;
    const double radiogenicDeltaKelvin =
        (activeProcessToggles.enableRadiogenicDecay && mantleArealHeatCapacity > 0.0)
            ? derivean::simulation::interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
                  interior, startAgeSeconds, deltaSeconds
              )
            : 0.0;
    const std::uint32_t flags =
        (activeProcessToggles.enableInteriorGeothermalHeat ? 1U : 0U) |
        (activeProcessToggles.enableCrustalGrowth ? 2U : 0U) |
        (activeProcessToggles.enableMantleConvectionAndPlumes ? 4U : 0U) |
        (twoLayerActive ? 8U : 0U) |
        (activeProcessToggles.enableDifferentiationAndIsostasy ? 16U : 0U);

    const float initialMantleTemperatureHigh =
        static_cast<float>(interior.initialMantlePotentialTemperatureKelvin);
    const float initialMantleTemperatureLow = static_cast<float>(
        interior.initialMantlePotentialTemperatureKelvin - static_cast<double>(initialMantleTemperatureHigh)
    );
    outReservoirParameters = glm::vec4{
        initialMantleTemperatureHigh,
        static_cast<float>(interior.minimumMantleTemperatureKelvin),
        static_cast<float>(mantleArealHeatCapacity),
        static_cast<float>(radiogenicDeltaKelvin),
    };
    outCrustParameters = glm::vec4{
        static_cast<float>(interior.crustThermalConductivityWattsPerMeterKelvin),
        static_cast<float>(interior.convectiveBoundaryLayerMinimumThicknessMeters),
        static_cast<float>(interior.crustThermalDiffusivitySquareMetersPerSecond),
        static_cast<float>(interior.maximumLithosphereThicknessMeters),
    };
    outConvectionParameters = glm::vec4{
        static_cast<float>(interior.convectiveReferenceTemperatureKelvin),
        static_cast<float>(interior.convectiveReferenceHeatFluxWattsPerSquareMeter),
        static_cast<float>(interior.convectiveNusseltExponent),
        static_cast<float>(flags),
    };
    outPlumeParameters = glm::vec4{
        static_cast<float>(interior.plumeHeatPipeThresholdTemperatureKelvin),
        static_cast<float>(interior.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin),
        static_cast<float>(interior.plumeBoundaryLayerThinningSensitivity),
        static_cast<float>(interior.upperMantleLateralDiffusivitySquareMetersPerSecond),
    };
    outTwoLayerParameters = glm::vec4{
        static_cast<float>(activeUpperFraction),
        static_cast<float>(upperReferenceTempKelvin),
        static_cast<float>(interior.lowerMantleLateralDiffusivitySquareMetersPerSecond),
        static_cast<float>(interior.broadInhibitionDiffusivitySquareMetersPerSecond),
    };
    const double rayleighPrefactor =
        derivean::simulation::interior::computeMantleRayleighPrefactorPerKelvin(
            interior, planetConfiguration.surfaceGravityMetersPerSecondSquared
        );
    outRayleighBenardParameters = glm::vec4{
        static_cast<float>(interior.broadInhibitionLengthMeters),
        static_cast<float>(rayleighPrefactor),
        static_cast<float>(interior.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin),
        static_cast<float>(interior.rayleighBenardMaxPlumeConductanceWattsPerSquareMeterKelvin),
    };
    outInverseHeatCapacitySplit = glm::vec4{invHigh, invMid, invLow, initialMantleTemperatureLow};
    outRayleighPhysicsParameters = glm::vec4{
        static_cast<float>(interior.rayleighBenardCriticalRayleighNumber),
        static_cast<float>(interior.mantleViscosityTemperatureScaleKelvin),
        static_cast<float>(interior.rayleighBenardAnomalyScaleKelvin),
        static_cast<float>(interior.rayleighBenardInhibitionGain),
    };
    const double log10RefViscosity =
        std::log10(std::max(interior.mantleReferenceViscosityPascalSeconds, 1.0e15));
    const auto baseMat = derivean::simulation::material::extractBaseMaterial(planetConfiguration.primaryFluidMaterial);
    const bool isSilicateWorld =
        baseMat == derivean::simulation::material::MaterialIdentifier::Peridotite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Basalt ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Andesite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Granite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Rhyolite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::Komatiite ||
        baseMat == derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    const float basaltSlot = isSilicateWorld
        ? static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
              derivean::simulation::material::MaterialIdentifier::Basalt
          ))
        : -1.0f;
    const float graniteSlot = isSilicateWorld
        ? static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
              derivean::simulation::material::MaterialIdentifier::Granite
          ))
        : -1.0f;
    const double initialMantleSourceMass = std::max(
        derivean::simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interior),
        1.0e6
    );
    const float initialMantleSourceMassHigh = static_cast<float>(initialMantleSourceMass);
    outInitialMantleSourceMassLow =
        static_cast<float>(initialMantleSourceMass - static_cast<double>(initialMantleSourceMassHigh));
    outDifferentiationDensityParameters = glm::vec4{
        static_cast<float>(interior.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter),
        initialMantleSourceMassHigh,
        static_cast<float>(interior.felsicCrustReferenceDensityKilogramsPerCubicMeter),
        static_cast<float>(log10RefViscosity),
    };
    outDifferentiationRateParameters = glm::vec4{
        static_cast<float>(interior.primaryCrustExtractionFraction),
        static_cast<float>(interior.plumeVolcanicExtractionRateMetersPerSecondAt100K),
        static_cast<float>(interior.maximumChemicalCrustThicknessMeters),
        static_cast<float>(interior.crustalReworkingThresholdThicknessMeters),
    };
    outIsostasyParameters = glm::vec4{
        static_cast<float>(interior.crustalReworkingTemperatureThresholdKelvin),
        static_cast<float>(interior.crustalReworkingTimescaleSeconds),
        static_cast<float>(interior.plumeDynamicSwellDepthMeters),
        static_cast<float>(interior.mantleThermalExpansivityPerKelvin),
    };
    outIsostasyBoundsParameters = glm::vec4{
        static_cast<float>(interior.lithosphericIsothermTemperatureKelvin),
        static_cast<float>(interior.maximumIsostaticReliefMeters),
        basaltSlot,
        graniteSlot,
    };
}

} // namespace derivean::render::simulation
