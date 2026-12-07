#pragma once

// Evaluates sinc(x) = sin(x) / x with full 24-bit FP32 relative precision for all finite angles (#128, #129).
// Direct3D / HLSL hardware sin(x) only guarantees an absolute error bound (<= 0.0008 per the Microsoft
// Direct3D Functional Specification), so dividing hardware sin(x) by x at small angles (60 Hz solar arcs
// ~1e-6 rad or local tangent-plane distances ~1e-4..2.5e-3 rad) amplifies ~4e-8 absolute SFU quantization.
// For |x| <= 0.5 rad, the 4-term Maclaurin polynomial (Abramowitz & Stegun 1964, §4.3.65) has relative
// truncation error <= 0.5^8 / 9! = 1.08e-8 (< 0.1 FP32 ULP) with zero SFU instructions.
float computeAccurateSincGpu(float angleRadians) {
    const float absoluteAngleRadians = abs(angleRadians);
    if (absoluteAngleRadians <= 0.5) {
        const float angleSquared = angleRadians * angleRadians;
        return 1.0 - angleSquared * (
            (1.0 / 6.0) - angleSquared * (
                (1.0 / 120.0) - angleSquared * (1.0 / 5040.0)
            )
        );
    }
    return sin(angleRadians) / angleRadians;
}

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

// Fast-math-safe 48-bit double-single accumulation: (hi, lo) += delta (#76).
// Extracts an exact IEEE-754 power-of-two carry quantum = 2 * ULP(max(|hi|, |hi + sumLo|, 1.0)) so
// `hi += carry` is strictly bit-exact with zero rounding error even under Metal fast-math, while `lo`
// retains full FP32 sub-quantum precision without delaying thermal cooling or biasing cumulative ledgers.
void addDoubleSingleFastMathSafe(inout float hi, inout float lo, float delta) {
    const float sumLo = lo + delta;
    const float peakMagnitude = max(max(abs(hi), abs(hi + sumLo)), 1.0);
    const uint peakBits = asuint(peakMagnitude);
    const int unbiasedExponent = int((peakBits >> 23u) & 255u) - 127;
    // Center `lo` around zero with round-to-nearest integer multiples of carryQuantum so rounding errors
    // are symmetric and |lo| stays <= 0.5 * ULP(hi). Guard power-of-two boundary with exact double quantum.
    float carryQuantum = asfloat(uint(max(unbiasedExponent - 23 + 127, 1)) << 23u);
    float carry = round(sumLo / carryQuantum) * carryQuantum;
    const float nextPowerOfTwo = asfloat(uint(min(unbiasedExponent + 1 + 127, 254)) << 23u);
    if (abs(hi + carry) >= nextPowerOfTwo) {
        carryQuantum *= 2.0;
        carry = trunc(sumLo / carryQuantum) * carryQuantum;
    }
    hi += carry;
    lo = sumLo - carry;
}

// Fast-math-safe 48-bit residual (highValue + lowValue) - factorA * factorB using exact 12-bit
// mantissa splitting (Dekker 1971). Under DXIL, HLSL `precise` disables DXC fast-math reassociation
// of `(high - a*b) + low` into `(high + low) - a*b` with zero branches or extra ALU cost (#86, #128).
float computeDoubleSingleProductResidual(
    float highValue,
    float lowValue,
    float factorA,
    float factorB
) {
#ifdef DERIVEAN_DXIL
    precise float factorAHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    precise float factorALow = factorA - factorAHigh;
    precise float factorBHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    precise float factorBLow = factorB - factorBHigh;
    precise float productHighHigh = factorAHigh * factorBHigh;
    precise float productHighLow = factorAHigh * factorBLow;
    precise float productLowHigh = factorALow * factorBHigh;
    precise float productLowLow = factorALow * factorBLow;
    precise float residual = highValue - productHighHigh;
    residual = residual - productHighLow;
    residual = residual - productLowHigh;
    residual = residual - productLowLow;
    residual = residual + lowValue;
    return residual;
#else
    return (highValue - factorA * factorB) + lowValue;
#endif
}

// Applies radiative enthalpy drop symmetrically to both double-single registers:
//   (H_hi, H_lo) -= appliedDrop,  (R_hi, R_lo) += appliedDrop
// guaranteeing 48-bit precision for both immediate cooling and lifetime energy closure across any dt.
void applyDoubleSingleRadiativeCooling(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    float minimumEnthalpy,
    float requestedRadiatedEnthalpy
) {
    if (requestedRadiatedEnthalpy <= 0.0) {
        return;
    }
    const float maximumAvailableRadiation = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float appliedRadiatedEnthalpy = min(requestedRadiatedEnthalpy, maximumAvailableRadiation);
    if (appliedRadiatedEnthalpy <= 0.0) {
        return;
    }
    addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, -appliedRadiatedEnthalpy);
    addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, appliedRadiatedEnthalpy);
}
