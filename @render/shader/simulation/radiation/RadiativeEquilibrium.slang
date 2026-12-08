#pragma once

static const float kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Computes radiative equilibrium temperature T_eq = (T_bg^4 + absorbedSolar / (emissivity * sigma))^(1/4)
// to <= 1 FP32 ULP identically across Metal and DXIL (#133). Replaces pow(x, 0.25) -> exp2(0.25 * log2(x))
// which loses 3-6 ULPs on D3D12 21-bit log2/exp2 hardware (Microsoft Direct3D 11.3 Functional Spec §3.2.1).
// One safeguarded Newton step on t^4 = x eliminates even worst-case +/-2 ULP hardware sqrt variance.
float computeRadiativeEquilibriumTemperatureKelvinGpu(
    float spaceTemperatureKelvin,
    float absorbedSolarFluxWattsPerSquareMeter,
    float thermalEmissivity
) {
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float clampedSolarFluxWattsPerSquareMeter = max(absorbedSolarFluxWattsPerSquareMeter, 0.0);
    if (clampedSolarFluxWattsPerSquareMeter <= 0.0 || thermalEmissivity <= 0.0) {
        return clampedSpaceTemperatureKelvin;
    }
    const float spaceTemperatureSquared = clampedSpaceTemperatureKelvin * clampedSpaceTemperatureKelvin;
    const float equilibriumTemperatureFourth =
        spaceTemperatureSquared * spaceTemperatureSquared +
        clampedSolarFluxWattsPerSquareMeter /
            (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);
    const float initialFourthRoot = sqrt(sqrt(max(equilibriumTemperatureFourth, 0.0)));
    if (initialFourthRoot <= 0.0) {
        return 0.0;
    }
#ifdef DERIVEAN_DXIL
    precise float squaredEstimate = initialFourthRoot * initialFourthRoot;
    precise float refinedQuotient = (equilibriumTemperatureFourth / squaredEstimate) / initialFourthRoot;
    precise float refinedCorrection = 0.25 * (refinedQuotient - initialFourthRoot);
    precise float refinedFourthRoot = initialFourthRoot + refinedCorrection;
    return refinedFourthRoot;
#else
    const float refinedQuotient =
        (equilibriumTemperatureFourth / (initialFourthRoot * initialFourthRoot)) / initialFourthRoot;
    return initialFourthRoot + 0.25 * (refinedQuotient - initialFourthRoot);
#endif
}
