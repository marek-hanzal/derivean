#pragma once

// Exact closed-form Stefan-Boltzmann radiative cooling step (Stefan 1879; Boltzmann 1884; CODATA 2018; Fixsen 2009):
//   dT/dt = -k * (T^4 - T_space^4),  k = (epsilon * sigma) / (rho * c_p * layerDepth)
// Uses a 3-term Taylor series when dimensionless x = 3 * k_eff * T^3 * dt < 1e-3 to preserve full
// FP32 mantissa precision on 60 Hz steps, and exact closed-form (1 + x)^(-1/3) for multi-year jumps.
static const float kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

float computeRadiativeTemperatureDropKelvin(
    float initialTemperatureKelvin,
    float thermalEmissivity,
    float inverseVolumetricHeatCapacity,
    float thermalLayerDepthMeters,
    float spaceTemperatureKelvin,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || thermalEmissivity <= 0.0 ||
        inverseVolumetricHeatCapacity <= 0.0 || thermalLayerDepthMeters <= 0.0 ||
        initialTemperatureKelvin <= spaceTemperatureKelvin) {
        return 0.0;
    }
    const float coolingRateCoefficient =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * inverseVolumetricHeatCapacity) /
        thermalLayerDepthMeters;
    const float backgroundRatio = spaceTemperatureKelvin / initialTemperatureKelvin;
    const float backgroundRatioSquared = backgroundRatio * backgroundRatio;
    const float effectiveCoolingRate =
        coolingRateCoefficient * max(0.0, 1.0 - backgroundRatioSquared * backgroundRatioSquared);
    const float initialCubed = initialTemperatureKelvin * initialTemperatureKelvin * initialTemperatureKelvin;
    const float dimensionlessDecay = 3.0 * effectiveCoolingRate * initialCubed * deltaSeconds;

    float temperatureDropKelvin = 0.0;
    if (dimensionlessDecay < 1.0e-3) {
        temperatureDropKelvin =
            initialTemperatureKelvin * dimensionlessDecay *
            ((1.0 / 3.0) - (2.0 / 9.0) * dimensionlessDecay + (14.0 / 81.0) * dimensionlessDecay * dimensionlessDecay);
    } else {
        const float cooledTemperature = initialTemperatureKelvin * pow(1.0 + dimensionlessDecay, -1.0 / 3.0);
        temperatureDropKelvin = max(0.0, initialTemperatureKelvin - cooledTemperature);
    }
    return min(temperatureDropKelvin, max(0.0, initialTemperatureKelvin - spaceTemperatureKelvin));
}

float computeOutgoingRadiativeFluxWattsPerSquareMeter(
    float thermalEmissivity,
    float temperatureKelvin,
    float spaceTemperatureKelvin
) {
    if (thermalEmissivity <= 0.0) {
        return 0.0;
    }
    const float clampedTemperature = max(temperatureKelvin, spaceTemperatureKelvin);
    const float temperatureSquared = clampedTemperature * clampedTemperature;
    const float spaceSquared = spaceTemperatureKelvin * spaceTemperatureKelvin;
    return thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           (temperatureSquared * temperatureSquared - spaceSquared * spaceSquared);
}

// Applies requested radiative enthalpy loss to FP32 conservedEnthalpy AND cumulativeRadiatedEnthalpy in exact
// IEEE-754 power-of-two quanta >= max(ULP(initialEnthalpy), ULP(cumulativeRadiated + pending)), retaining the
// unapplied sub-quantum fraction in radiativeResidual (#76).
// Because every transferred quantum is an exact integer multiple of both operands' ULP:
//  1) initialEnthalpy - exactDecrement is bit-exact with zero rounding error (immune to Metal fast-math),
//  2) cumulativeRadiated + exactDecrement is ALSO bit-exact even after multi-year jumps when R >> H,
//  3) E_thermal + E_radiated == E_0 closes bit-for-bit across jump-to-live boundaries with zero secular bias.
void applyCompensatedRadiativeCooling(
    float initialEnthalpy,
    float minimumEnthalpy,
    float cumulativeRadiatedEnthalpy,
    float requestedRadiatedEnthalpy,
    inout float radiativeResidual,
    out float cooledEnthalpyOut,
    out float appliedRadiatedEnthalpyOut
) {
    const float pendingRadiatedEnthalpy = radiativeResidual + requestedRadiatedEnthalpy;
    if (pendingRadiatedEnthalpy <= 0.0) {
        cooledEnthalpyOut = initialEnthalpy;
        appliedRadiatedEnthalpyOut = 0.0;
        radiativeResidual = pendingRadiatedEnthalpy;
        return;
    }

    const float maximumAvailableRadiation = max(0.0, initialEnthalpy - minimumEnthalpy);
    if (pendingRadiatedEnthalpy >= maximumAvailableRadiation) {
        cooledEnthalpyOut = minimumEnthalpy;
        appliedRadiatedEnthalpyOut = maximumAvailableRadiation;
        radiativeResidual = 0.0;
        return;
    }

    const float governingMagnitude = max(
        max(initialEnthalpy, cumulativeRadiatedEnthalpy + pendingRadiatedEnthalpy),
        1.0
    );
    const uint magnitudeBits = asuint(governingMagnitude);
    const int unbiasedExponent = int((magnitudeBits >> 23u) & 255u) - 127;
    const float ulpQuantum = asfloat(uint(max(unbiasedExponent - 23 + 127, 1)) << 23u);
    const float quantizedDecrement = floor(pendingRadiatedEnthalpy / ulpQuantum) * ulpQuantum;

    if (quantizedDecrement <= 0.0) {
        cooledEnthalpyOut = initialEnthalpy;
        appliedRadiatedEnthalpyOut = 0.0;
        radiativeResidual = pendingRadiatedEnthalpy;
        return;
    }

    cooledEnthalpyOut = initialEnthalpy - quantizedDecrement;
    appliedRadiatedEnthalpyOut = quantizedDecrement;
    radiativeResidual = pendingRadiatedEnthalpy - quantizedDecrement;
}
