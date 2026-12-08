#pragma once

// Slice 4.3 (#95): Explicit 3-layer separation (Chemical Crust / Mechanical Lithosphere / Asthenosphere),
// conserved-mass magmatic differentiation, crust age, and Airy + thermal isostatic topography (GPU-only authority, #112).
float computeCrustBulkDensityGpu(float4 diffDensityParams, float felsicFraction) {
    const float rhoMantle = max(diffDensityParams.x, 1000.0);
    const float rhoFelsic = max(diffDensityParams.z, 1000.0);
    const float f = clamp(felsicFraction, 0.0, 1.0);
    const float specificVolume = f / rhoFelsic + (1.0 - f) / rhoMantle;
    return 1.0 / max(specificVolume, 1.0e-12);
}

float computeAsthenosphereLog10ViscosityGpu(
    float4 diffDensityParams,
    float4 twoLayerParams,
    float4 rbPhysicsParams,
    float upperMantleTempKelvin
) {
    const float log10Ref = diffDensityParams.w;
    const float upperRefTemp = twoLayerParams.y;
    const float thetaFk = max(rbPhysicsParams.y, 1.0);
    const float deltaLog10 = -(upperMantleTempKelvin - upperRefTemp) / (thetaFk * 2.30258509);
    return clamp(log10Ref + deltaLog10, 18.0, 25.0);
}

// Dry upper-mantle peridotite isobaric equilibrium batch partial-melt fraction F(P, T_u) in [0, 1]
// following Katz, Spiegelman & Langmuir (2003, G3, §2.1 Eq. 2-10 & Table 2) at P = 3.5 GPa (~108 km
// upper-asthenosphere melting zone).
//
// Input temperature contract and latent heat accounting:
//   `upperMantleTemperatureKelvin` is the actual equilibrium in-situ upper-mantle temperature T_u [K]
//   (the same equilibrium temperature governing Frank-Kamenetskii olivine viscosity, Rayleigh-Benard
//   buoyancy, heat-pipe conductance, conductive flux, and crustal reworking), NOT an unmelted adiabatic
//   potential temperature T_p and NOT an enthalpy-equivalent temperature theta = T + F * L / c_p.
//   In Katz et al. (2003) §2.1, F(P, T) is a direct function of equilibrium temperature T satisfying
//   F(P, T_solidus) = 0 and F(P, T_liquidus) = 1. Latent heat of fusion (Delta S ~= 400 J/(kg*K),
//   McKenzie & Bickle 1988; Katz et al. 2003 §4) enters the isentropic decompression energy balance
//   relating T_p to equilibrium T along an ascending adiabat and must NOT be added to (T_liquidus - T_solidus)
//   when evaluating F(P, T_u). Surface magma fusion/crystallization latent heat is conserved separately
//   via fixed-grid total enthalpy theta = T + phi_m * L_f / c_p in PhaseEquilibriumCommon.slang.
//
// Katz et al. (2003) Table 2 constants evaluated at P = 3.5 GPa (X_H2O = 0, M_cpx = 0.15):
//   T_solidus(3.5 GPa)        = 1085.7 + 132.9*3.5 - 5.1*3.5^2 + 273.15 = 1761.525 K (1488.375 C)
//   T_liquidus_lherz(3.5 GPa) = 1475.0 +  80.0*3.5 - 3.2*3.5^2 + 273.15 = 1988.950 K (1715.800 C)
//   T_liquidus(3.5 GPa)       = 1780.0 +  45.0*3.5 - 2.0*3.5^2 + 273.15 = 2186.150 K (1913.000 C)
//   R_cpx(3.5 GPa)            = 0.5 + 0.08*3.5 = 0.78
//   F_cpx_out(3.5 GPa)        = M_cpx / R_cpx = 0.15 / 0.78 = 5/26 ~= 0.19230769
//   T_cpx_out(3.5 GPa)        = T_solidus + F_cpx_out^(2/3) * (T_liquidus_lherz - T_solidus)
//                             ~= 1837.295934 K (1564.145934 C)
//   Branch 1 (lherzolite, T_solidus < T_u <= T_cpx_out, beta_1 = 1.5):
//     F = ((T_u - T_solidus) / (T_liquidus_lherz - T_solidus))^(3/2)
//   Branch 2 (harzburgite after clinopyroxene exhaustion, T_cpx_out < T_u < T_liquidus, beta_2 = 1.5):
//     F = F_cpx_out + (1 - F_cpx_out) * ((T_u - T_cpx_out) / (T_liquidus - T_cpx_out))^(3/2)
float computeMantleExcessAboveSolidusKelvinGpu(
    float initialMantleTemperatureHighKelvin,
    float initialMantleTemperatureLowKelvin,
    float minimumMantleTemperatureKelvin,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow
) {
    // Katz et al. (2003, Table 2) dry peridotite solidus at P = 3.5 GPa:
    //   T_solidus = 1085.7 + 132.9*3.5 - 5.1*3.5^2 + 273.15 = 1761.525 K.
    // Fast-math-proof 1/32768 K integer-tick cancellation: for |T| >= 256 K, every IEEE-754 FP32 value
    // is an exact integer multiple of 2^-15 K, so converting both T_0 and delta_hi into 32-bit integer
    // ticks eliminates them completely from the final floating-point sum and prevents Metal/DXIL fast-math
    // reassociation from quantizing near-solidus excesses to 1 ULP of 1761.5 K (1.22e-4 K).
    const float clampedUpperTemperatureKelvin = max(
        initialMantleTemperatureHighKelvin + (initialMantleTemperatureLowKelvin + upperMantleDeltaHigh + upperMantleDeltaLow),
        minimumMantleTemperatureKelvin
    );
    if (clampedUpperTemperatureKelvin < 1760.0) {
        return -2.0;
    }
    if (clampedUpperTemperatureKelvin > 2188.0) {
        return 426.0;
    }
    const int dryPeridotiteSolidusTicks = 57721651;                 // floor(1761.525 * 32768)
    const float dryPeridotiteSolidusResidualKelvin = 0.000006103515625; // 0.2 / 32768 = 1761.525 - 57721651/32768
    const int initialTemperatureTicks = int(round(initialMantleTemperatureHighKelvin * 32768.0));
    const int deltaTemperatureTicks = int(round(upperMantleDeltaHigh * 32768.0));
    const int excessTemperatureTicks = (initialTemperatureTicks - dryPeridotiteSolidusTicks) + deltaTemperatureTicks;
    const float deltaSubTickResidualKelvin =
        (abs(upperMantleDeltaHigh) < 256.0)
            ? (upperMantleDeltaHigh - float(deltaTemperatureTicks) * (1.0 / 32768.0))
            : 0.0;
    return float(excessTemperatureTicks) * (1.0 / 32768.0) +
           ((initialMantleTemperatureLowKelvin + upperMantleDeltaLow) +
            deltaSubTickResidualKelvin - dryPeridotiteSolidusResidualKelvin);
}

float computeMantleBatchMeltFractionFromExcessGpu(float excessAboveSolidusKelvin) {
    if (excessAboveSolidusKelvin <= 0.0) {
        return 0.0;
    }
    const float liquidusExcessAboveSolidusKelvin = 424.625; // 2186.15 - 1761.525 K (exact)
    if (excessAboveSolidusKelvin >= liquidusExcessAboveSolidusKelvin) {
        return 1.0;
    }
    const float clinopyroxeneExhaustionMeltFraction = 5.0 / 26.0;
    const float clinopyroxeneExhaustionExcessKelvin = 75.770934050829; // T_cpx_out - T_solidus
    const float inverseLherzoliteSpanPerKelvin = 1.0 / 227.425;
    const float harzburgiteLiquidusSpanKelvin =
        liquidusExcessAboveSolidusKelvin - clinopyroxeneExhaustionExcessKelvin;
    const float inverseHarzburgiteSpanPerKelvin = 1.0 / harzburgiteLiquidusSpanKelvin;

    // SIMD-coherent branchless two-branch Katz et al. (2003) evaluation: zero warp divergence,
    // zero runtime divisions, and a single hardware sqrt across lherzolite and harzburgite regimes.
    const float4 lherzoliteBranchParameters = float4(
        0.0,
        inverseLherzoliteSpanPerKelvin,
        0.0,
        1.0
    );
    const float4 harzburgiteBranchParameters = float4(
        clinopyroxeneExhaustionExcessKelvin,
        inverseHarzburgiteSpanPerKelvin,
        clinopyroxeneExhaustionMeltFraction,
        1.0 - clinopyroxeneExhaustionMeltFraction
    );
    const bool isHarzburgiteBranch = (excessAboveSolidusKelvin > clinopyroxeneExhaustionExcessKelvin);
    const float4 branchParameters = select(
        bool4(isHarzburgiteBranch, isHarzburgiteBranch, isHarzburgiteBranch, isHarzburgiteBranch),
        harzburgiteBranchParameters,
        lherzoliteBranchParameters
    );

    const float normalizedTemperature = clamp(
        (excessAboveSolidusKelvin - branchParameters.x) * branchParameters.y,
        0.0,
        1.0
    );
    return branchParameters.z + branchParameters.w * (normalizedTemperature * sqrt(normalizedTemperature));
}

float computeMechanicalLithosphereThicknessGpu(
    float4 crustParams,
    float4 isostasyBoundsParams,
    float conductiveLidMeters,
    float chemicalCrustMeters,
    float surfaceTempKelvin,
    float upperMantleTempKelvin
) {
    const float safeLid = max(conductiveLidMeters, 0.0);
    const float safeChem = max(chemicalCrustMeters, 0.0);
    const float maxLith = max(crustParams.w, 1.0);
    const float lithIsotherm = isostasyBoundsParams.x;
    float thermalRigidDepth = 0.0;
    if (surfaceTempKelvin < lithIsotherm) {
        const float denom = max(upperMantleTempKelvin - surfaceTempKelvin, 50.0);
        const float isothermRatio = clamp((lithIsotherm - surfaceTempKelvin) / denom, 0.0, 1.5);
        thermalRigidDepth = safeLid * (1.0 + 0.35 * isothermRatio);
    }
    return clamp(max(safeChem, thermalRigidDepth), 0.0, maxLith);
}
