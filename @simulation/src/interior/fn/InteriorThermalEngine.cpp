// Cohesive Bulk Silicate Earth deep interior heat engine: 4-isotope radiogenic integral, mantle plumes/heat-pipe,
// buoyant convective return flow, continuous Stefan crust growth/erosion (Wright omega), and two-reservoir exchange (481 lines).
#include "interior/fn/InteriorThermalEngine.hpp"

#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

namespace {

struct RadiogenicIsotope {
    double presentPowerWattsPerKilogram;
    double halfLifeSeconds;
};

std::array<RadiogenicIsotope, 4> getRadiogenicIsotopes(const PlanetInteriorConfiguration& configuration) noexcept {
    return {{
        {configuration.uranium238PresentPowerWattsPerKilogram, configuration.uranium238HalfLifeSeconds},
        {configuration.uranium235PresentPowerWattsPerKilogram, configuration.uranium235HalfLifeSeconds},
        {configuration.thorium232PresentPowerWattsPerKilogram, configuration.thorium232HalfLifeSeconds},
        {configuration.potassium40PresentPowerWattsPerKilogram, configuration.potassium40HalfLifeSeconds},
    }};
}

double computeOneMinusExpMinusX(double x) noexcept {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x < 1.0e-4) {
        return x * (1.0 - x * (0.5 - x * (1.0 / 6.0)));
    }
    return -std::expm1(-x);
}

// Solves w + ln(w) = r (Wright omega function, w > 0) for semigroup-exact Stefan basal thermal erosion.
double solveWrightOmega(double r) noexcept {
    if (r < -30.0) {
        return 0.0;
    }
    double w = (r < -1.0) ? std::exp(r) : std::max(r - std::log(std::max(r, 1.0)), 0.1);
    for (int iteration = 0; iteration < 6; ++iteration) {
        const double safeW = std::max(w, 1.0e-30);
        const double f = safeW + std::log(safeW) - r;
        const double fp = 1.0 + 1.0 / safeW;
        w = std::max(safeW - f / fp, 1.0e-30);
    }
    return w;
}

} // namespace

double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    return std::max(0.0, configuration.mantleReferenceDensityKilogramsPerCubicMeter) *
           std::max(0.0, configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin) *
           std::max(0.0, configuration.mantleEffectiveThermalThicknessMeters);
}

double computeInstantaneousRadiogenicPowerWattsPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double planetaryAgeSeconds
) noexcept {
    if (!configuration.enableRadiogenicDecay) {
        return 0.0;
    }
    const double clampedAgeSeconds = std::max(0.0, planetaryAgeSeconds);
    const double timeBeforePresentSeconds = configuration.radiogenicReferenceAgeSeconds - clampedAgeSeconds;
    double totalPowerWattsPerKilogram = 0.0;

    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        totalPowerWattsPerKilogram +=
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentSeconds);
    }
    return totalPowerWattsPerKilogram;
}

double computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept {
    if (!configuration.enableRadiogenicDecay || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const double clampedStartAgeSeconds = std::max(0.0, startPlanetaryAgeSeconds);
    const double timeBeforePresentAtStart = configuration.radiogenicReferenceAgeSeconds - clampedStartAgeSeconds;
    double totalSpecificEnergyJoulesPerKilogram = 0.0;

    // Exact closed-form analytical integral over [t0, t0 + dt]:
    //   int_{t0}^{t0+dt} H_i(t) dt = H_i(t0) * (1 - exp(-lambda_i * dt)) / lambda_i
    // Uses -expm1(-lambda_i * dt) so both 1/60 s frames and 1 Gyr jumps are semigroup-exact to < 1e-15.
    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        const double powerAtStart =
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentAtStart);
        const double decayArgument = decayConstant * deltaSeconds;
        const double integratedDuration = (decayArgument < 1.0e-7)
            ? (deltaSeconds * (1.0 - 0.5 * decayArgument + (1.0 / 6.0) * decayArgument * decayArgument))
            : (-std::expm1(-decayArgument) / decayConstant);
        totalSpecificEnergyJoulesPerKilogram += powerAtStart * integratedDuration;
    }
    return totalSpecificEnergyJoulesPerKilogram;
}

double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept {
    if (configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    return computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
               configuration, startPlanetaryAgeSeconds, deltaSeconds
           ) /
           configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
}

double computeEffectiveBoundaryLayerThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin
) noexcept {
    const double baseThickness = std::max(configuration.convectiveBoundaryLayerMinimumThicknessMeters, 1.0);
    if (!configuration.enableMantleConvectionAndPlumes || configuration.plumeBoundaryLayerThinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const double anomalyKelvin = mantleTemperatureKelvin - configuration.initialMantlePotentialTemperatureKelvin;
    const double exponent = std::clamp(
        -configuration.plumeBoundaryLayerThinningSensitivity * (anomalyKelvin / 500.0),
        -3.5,
        2.0
    );
    return std::clamp(baseThickness * std::exp(exponent), 1.0, baseThickness * 8.0);
}

double computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double crustThicknessMeters
) noexcept {
    if (!configuration.enableMantleConvectionAndPlumes ||
        configuration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin <= 0.0) {
        return 0.0;
    }
    const double excessAboveThreshold = mantleTemperatureKelvin - configuration.plumeHeatPipeThresholdTemperatureKelvin;
    if (excessAboveThreshold <= 0.0) {
        return 0.0;
    }
    // Mature thick lithosphere seals off early Hadean flood heat-piping smoothly (Moore & Webb 2013).
    constexpr double kHeatPipeLithosphereScaleMeters = 500.0;
    const double normalizedThickness = std::max(0.0, crustThicknessMeters) / kHeatPipeLithosphereScaleMeters;
    const double lithosphereTransmission = 1.0 / (1.0 + normalizedThickness * normalizedThickness);
    const double normalizedExcess = excessAboveThreshold / 200.0;
    return configuration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin *
           normalizedExcess * normalizedExcess * lithosphereTransmission;
}

double computeLateralMantleEdgeHeatFlux(
    const PlanetInteriorConfiguration& configuration,
    double firstMantleTemperatureDeltaKelvin,
    double secondMantleTemperatureDeltaKelvin,
    double firstConvectivePotentialKelvin,
    double secondConvectivePotentialKelvin,
    double edgeLengthMeters,
    double centerDistanceMeters,
    double minimumIncidentCellAreaSquareMeters,
    double deltaSeconds
) noexcept {
    const double thermalDiffusivity =
        std::max(0.0, configuration.mantleLateralConvectiveDiffusivitySquareMetersPerSecond);
    const double returnDiffusivity =
        std::max(0.0, configuration.mantleConvectiveReturnDiffusivitySquareMetersPerSecond);
    const double totalDiffusivity = thermalDiffusivity + returnDiffusivity;
    if (!configuration.enableInteriorGeothermalHeat ||
        !configuration.enableMantleConvectionAndPlumes ||
        totalDiffusivity <= 0.0 ||
        edgeLengthMeters <= 0.0 || centerDistanceMeters <= 0.0 || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const double geometricFactor = edgeLengthMeters / std::max(centerDistanceMeters, 1.0);
    double stabilityScale = 1.0;
    // Symmetric per-edge explicit stability limit applied proportionally to (diffusion + return flow).
    if (minimumIncidentCellAreaSquareMeters > 0.0) {
        const double maxStableDiffusivity =
            (0.18 * minimumIncidentCellAreaSquareMeters) / (6.0 * geometricFactor * deltaSeconds);
        if (totalDiffusivity > maxStableDiffusivity) {
            stabilityScale = maxStableDiffusivity / totalDiffusivity;
        }
    }
    const double effectiveThermalDiffusivity = thermalDiffusivity * stabilityScale;
    const double effectiveReturnDiffusivity = returnDiffusivity * stabilityScale;

    // Symmetric vigor attenuation in [0, 1] tapers convective return flow smoothly as the mantle
    // cools toward the silicate solidus while preserving exact antisymmetry J_ij = -J_ji.
    const double meanEdgeMantleTemperature =
        configuration.initialMantlePotentialTemperatureKelvin +
        0.5 * (firstMantleTemperatureDeltaKelvin + secondMantleTemperatureDeltaKelvin);
    const double superSolidusSpan = std::max(
        configuration.initialMantlePotentialTemperatureKelvin - configuration.crustSolidusTemperatureKelvin,
        1.0
    );
    const double vigorScale = std::clamp(
        (meanEdgeMantleTemperature - configuration.crustSolidusTemperatureKelvin) / superSolidusSpan,
        0.0,
        1.0
    );
    const double thermalGradient = firstMantleTemperatureDeltaKelvin - secondMantleTemperatureDeltaKelvin;
    const double ambientGradient =
        (firstMantleTemperatureDeltaKelvin - vigorScale * firstConvectivePotentialKelvin) -
        (secondMantleTemperatureDeltaKelvin - vigorScale * secondConvectivePotentialKelvin);
    return geometricFactor *
           (effectiveThermalDiffusivity * thermalGradient + effectiveReturnDiffusivity * ambientGradient);
}

double computeConvectiveEquilibriumCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin
) noexcept {
    const double temperatureContrast = std::max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const double referenceContrast = std::max(configuration.convectiveReferenceTemperatureKelvin - 300.0, 1.0);
    const double normalizedContrast = temperatureContrast / referenceContrast;
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureKelvin);
    const double convectiveFlux = std::max(
        configuration.convectiveReferenceHeatFluxWattsPerSquareMeter *
            std::pow(normalizedContrast, configuration.convectiveNusseltExponent),
        1.0e-5
    );
    const double rawThickness =
        (configuration.crustThermalConductivityWattsPerMeterKelvin * temperatureContrast) / convectiveFlux -
        boundaryLayerThickness;
    return std::clamp(rawThickness, 0.0, configuration.maximumLithosphereThicknessMeters);
}

double resolveInitialCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    bool isMoltenSilicateRegime
) noexcept {
    if (configuration.initialCrustThicknessMeters >= 0.0) {
        return std::clamp(
            configuration.initialCrustThicknessMeters, 0.0, configuration.maximumLithosphereThicknessMeters
        );
    }
    if (isMoltenSilicateRegime &&
        surfaceSolidFraction < material::rheologicalLockupSolidFraction &&
        surfaceTemperatureKelvin >= configuration.crustSolidusTemperatureKelvin) {
        return 0.0;
    }
    return computeConvectiveEquilibriumCrustThicknessMeters(
        configuration, mantleTemperatureKelvin, surfaceTemperatureKelvin
    );
}

double advanceCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double currentCrustThicknessMeters,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double deltaSeconds
) noexcept {
    const double clampedCrust = std::clamp(
        currentCrustThicknessMeters, 0.0, configuration.maximumLithosphereThicknessMeters
    );
    if (!configuration.enableCrustalGrowth || deltaSeconds <= 0.0 ||
        configuration.crustThermalDiffusivitySquareMetersPerSecond <= 0.0) {
        return clampedCrust;
    }

    const double twoKappaDt = 2.0 * configuration.crustThermalDiffusivitySquareMetersPerSecond * deltaSeconds;
    const double currentSquared = clampedCrust * clampedCrust;

    // Silicate crust erodes from above only when mobile surface matter is actually molten silicate
    // (above silicate solidus), never beneath cold liquid oceans such as 280 K Water (#93).
    const bool isMoltenSilicateSurface =
        (surfaceSolidFraction < material::rheologicalLockupSolidFraction) &&
        (surfaceTemperatureKelvin >= configuration.crustSolidusTemperatureKelvin);
    if (isMoltenSilicateSurface) {
        return std::sqrt(std::max(0.0, currentSquared - twoKappaDt));
    }
    if (mantleTemperatureKelvin - surfaceTemperatureKelvin <= 1.0e-3) {
        return clampedCrust;
    }

    // Semigroup-exact Stefan half-space cooling ODE in u = d^2 toward active equilibrium lithosphere u_eq:
    //   du/dt = 2*kappa*(1 - u/u_eq)  =>  u(t + dt) = u(t) + (u_eq - u(t)) * (1 - exp(-2*kappa*dt / u_eq))
    // Active magmatic heat-piping above hot plumes lowers local d_eq and thermally erodes thin crust smoothly.
    const double temperatureContrast = std::max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const double referenceContrast = std::max(configuration.convectiveReferenceTemperatureKelvin - 300.0, 1.0);
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureKelvin);
    const double activeHeatPipeFlux =
        computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(configuration, mantleTemperatureKelvin, clampedCrust) *
        temperatureContrast;
    const double activeTotalFlux = std::max(
        configuration.convectiveReferenceHeatFluxWattsPerSquareMeter *
                std::pow(temperatureContrast / referenceContrast, configuration.convectiveNusseltExponent) +
            activeHeatPipeFlux,
        1.0e-5
    );
    // Unclamped total equilibrium thermal thickness D_eq = k * dT / q_basal > 0 (never singular at d_eq = 0).
    const double rawEquilibriumTotalThickness = std::clamp(
        (configuration.crustThermalConductivityWattsPerMeterKelvin * temperatureContrast) / activeTotalFlux,
        1.0e-3,
        configuration.maximumLithosphereThicknessMeters + boundaryLayerThickness
    );
    const double equilibriumThickness = std::clamp(
        rawEquilibriumTotalThickness - boundaryLayerThickness,
        0.0,
        configuration.maximumLithosphereThicknessMeters
    );
    if (clampedCrust < equilibriumThickness) {
        // Growth branch: semigroup-exact Stefan half-space cooling ODE in u = d^2 toward u_eq.
        const double equilibriumSquared = equilibriumThickness * equilibriumThickness;
        const double relaxationArgument = twoKappaDt / equilibriumSquared;
        const double relaxationFactor = computeOneMinusExpMinusX(relaxationArgument);
        const double updatedSquared =
            std::max(0.0, currentSquared + (equilibriumSquared - currentSquared) * relaxationFactor);
        return std::clamp(std::sqrt(updatedSquared), 0.0, configuration.maximumLithosphereThicknessMeters);
    }
    if (clampedCrust > equilibriumThickness) {
        // Basal thermal erosion branch: exact semigroup-invariant solution of dD/dt = -kappa * (1/D_eq - 1/D)
        // with D = d + boundaryLayerThickness > D_eq. Smooth C^inf across d_eq = 0 (D_eq == boundaryLayerThickness)
        // with physically bounded melting rate <= kappa / D_eq.
        const double currentTotalThickness = clampedCrust + boundaryLayerThickness;
        const double initialExcessRatio =
            (currentTotalThickness - rawEquilibriumTotalThickness) / rawEquilibriumTotalThickness;
        if (initialExcessRatio <= 1.0e-12) {
            return equilibriumThickness;
        }
        const double decayArgument =
            (configuration.crustThermalDiffusivitySquareMetersPerSecond * deltaSeconds) /
            (rawEquilibriumTotalThickness * rawEquilibriumTotalThickness);
        const double rhs = initialExcessRatio + std::log(initialExcessRatio) - decayArgument;
        const double updatedExcessRatio = solveWrightOmega(rhs);
        const double updatedTotalThickness = rawEquilibriumTotalThickness * (1.0 + updatedExcessRatio);
        return std::clamp(
            updatedTotalThickness - boundaryLayerThickness,
            0.0,
            configuration.maximumLithosphereThicknessMeters
        );
    }
    return clampedCrust;
}

double computeInstantaneousGeothermalFluxWattsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double crustThicknessMeters
) noexcept {
    if (!configuration.enableInteriorGeothermalHeat) {
        return 0.0;
    }
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureKelvin);
    const double effectiveThickness = std::max(std::max(0.0, crustThicknessMeters) + boundaryLayerThickness, 1.0);
    const double conductiveConductance = configuration.crustThermalConductivityWattsPerMeterKelvin / effectiveThickness;
    const double heatPipeConductance = computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
        configuration, mantleTemperatureKelvin, crustThicknessMeters
    );
    return (conductiveConductance + heatPipeConductance) * (mantleTemperatureKelvin - surfaceTemperatureKelvin);
}

InteriorThermalStepResult advanceCellInteriorThermalExchange(
    const PlanetInteriorConfiguration& configuration,
    const material::MaterialProperties& surfaceMaterialProperties,
    double surfaceDepthMeters,
    double surfaceSpecificEnthalpyEquivalentKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double mantleTemperatureDeltaKelvin,
    double crustThicknessMeters,
    double radiogenicMantleDeltaTemperatureKelvin,
    double minimumSurfaceSpecificEnthalpyEquivalentKelvin,
    double maximumSurfaceSpecificEnthalpyEquivalentKelvin,
    double deltaSeconds
) noexcept {
    InteriorThermalStepResult result{};
    result.updatedSurfaceSpecificEnthalpyEquivalentKelvin = surfaceSpecificEnthalpyEquivalentKelvin;
    result.updatedMantleTemperatureDeltaKelvin = mantleTemperatureDeltaKelvin;
    result.updatedCrustThicknessMeters = crustThicknessMeters;

    const double mantleArealHeatCapacity = computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(configuration);
    const double surfaceVolumetricHeatCapacity =
        surfaceMaterialProperties.referenceDensityKilogramsPerCubicMeter *
        surfaceMaterialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double safeDepthMeters = std::max(surfaceDepthMeters, 1.0e-3);
    const double surfaceArealHeatCapacity = surfaceVolumetricHeatCapacity * safeDepthMeters;

    if (!configuration.enableInteriorGeothermalHeat || deltaSeconds <= 0.0 ||
        mantleArealHeatCapacity <= 0.0 || surfaceArealHeatCapacity <= 0.0) {
        return result;
    }

    // 1. Add exact analytical radiogenic heating to mantle temperature delta (conserved in E_mantle - E_rad).
    const double appliedRadiogenicDeltaKelvin = std::max(0.0, radiogenicMantleDeltaTemperatureKelvin);
    const double mantleDeltaAfterRadiogenic = mantleTemperatureDeltaKelvin + appliedRadiogenicDeltaKelvin;
    const double mantleTemperatureAfterRadiogenic = std::max(
        configuration.initialMantlePotentialTemperatureKelvin + mantleDeltaAfterRadiogenic,
        configuration.minimumMantleTemperatureKelvin
    );
    result.radiogenicMantleDeltaTemperatureKelvin = appliedRadiogenicDeltaKelvin;

    // 2. Advance conductive/convective crust thickness analytically and evaluate midpoint conductance.
    const double updatedCrustThickness = advanceCrustThicknessMeters(
        configuration,
        crustThicknessMeters,
        mantleTemperatureAfterRadiogenic,
        surfaceTemperatureKelvin,
        surfaceSolidFraction,
        deltaSeconds
    );
    result.updatedCrustThicknessMeters = updatedCrustThickness;

    const double midpointCrustThickness = 0.5 * (std::max(0.0, crustThicknessMeters) + updatedCrustThickness);
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureAfterRadiogenic);
    const double effectiveThickness = std::max(midpointCrustThickness + boundaryLayerThickness, 1.0);
    const double conductiveConductance = configuration.crustThermalConductivityWattsPerMeterKelvin / effectiveThickness;
    const double heatPipeConductance = computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
        configuration, mantleTemperatureAfterRadiogenic, midpointCrustThickness
    );
    const double conductance = conductiveConductance + heatPipeConductance;

    // 3. Exact unconditionally-stable two-reservoir exponential thermal exchange:
    //      C_red = (C_s * C_m) / (C_s + C_m)
    //      Q_exch = C_red * (T_m - T_s) * (1 - exp(-G * dt / C_red))
    //    Guaranteed symmetric: C_s * deltaTheta_s + C_m * deltaT_m == 0 identically.
    const double reducedHeatCapacity =
        (surfaceArealHeatCapacity * mantleArealHeatCapacity) / (surfaceArealHeatCapacity + mantleArealHeatCapacity);
    const double relaxationArgument = (conductance * deltaSeconds) / std::max(reducedHeatCapacity, 1.0);
    const double exchangeFactor = computeOneMinusExpMinusX(relaxationArgument);
    const double requestedExchangeJoulesPerSquareMeter =
        reducedHeatCapacity * (mantleTemperatureAfterRadiogenic - surfaceTemperatureKelvin) * exchangeFactor;

    const double maxSurfaceGainJoulesPerSquareMeter =
        std::max(0.0, maximumSurfaceSpecificEnthalpyEquivalentKelvin - surfaceSpecificEnthalpyEquivalentKelvin) *
        surfaceArealHeatCapacity;
    const double maxSurfaceLossJoulesPerSquareMeter =
        std::max(0.0, surfaceSpecificEnthalpyEquivalentKelvin - minimumSurfaceSpecificEnthalpyEquivalentKelvin) *
        surfaceArealHeatCapacity;
    const double maxMantleLossJoulesPerSquareMeter =
        std::max(0.0, mantleTemperatureAfterRadiogenic - configuration.minimumMantleTemperatureKelvin) *
        mantleArealHeatCapacity;

    const double appliedExchangeJoulesPerSquareMeter = std::clamp(
        requestedExchangeJoulesPerSquareMeter,
        -maxSurfaceLossJoulesPerSquareMeter,
        std::min(maxSurfaceGainJoulesPerSquareMeter, maxMantleLossJoulesPerSquareMeter)
    );

    const double surfaceDeltaTheta = appliedExchangeJoulesPerSquareMeter / surfaceArealHeatCapacity;
    const double mantleDeltaFromExchange = -appliedExchangeJoulesPerSquareMeter / mantleArealHeatCapacity;

    result.updatedSurfaceSpecificEnthalpyEquivalentKelvin = surfaceSpecificEnthalpyEquivalentKelvin + surfaceDeltaTheta;
    result.updatedMantleTemperatureDeltaKelvin = mantleDeltaAfterRadiogenic + mantleDeltaFromExchange;
    result.geothermalSurfaceDeltaEnthalpyEquivalentKelvin = surfaceDeltaTheta;
    result.geothermalMantleDeltaTemperatureKelvin = mantleDeltaFromExchange;
    result.basalGeothermalFluxWattsPerSquareMeter = appliedExchangeJoulesPerSquareMeter / deltaSeconds;
    return result;
}

} // namespace derivean::simulation::interior
