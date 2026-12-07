// Cohesive GPU-authoritative single-pass 4-domain surface initializer sharing exact PhaseEquilibriumCommon and
// SurfaceDelaunayPatchCommon rules with SurfaceContinuumShift.comp (zero CPU surface physics, #112, #111, #129; 307 lines).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "simulation/SurfaceDelaunayPatchCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

struct SurfaceInitializeUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 fallbackEnthalpyAndMaterial;    // x = fallbackThetaHigh, y = fallbackThetaLow, z = thermoMatIdx, w = fallbackThermalDepth
    float4 enthalpyBoundsAndScale;         // x = initMinEnthalpy, y = effectiveFloorEnthalpy, z = maxEnthalpy, w = thermalAnomalyScale
    float4 planetPatchParameters;          // x = triangleCount, y = planetRadiusMeters, z = refFluidDepthMeters, w = diffActiveFlag
    float4 crustReliefWaveVectorAndPhase[8];
    float4 crustReliefAmplitudes03;
    float4 crustReliefAmplitudes47;
    float4 waveModeKAndAmplitude[12];      // x = kEast, y = kNorth, z = amplitudeMeters, w = waveSpeedMetersPerSecond
    float4 waveModeTemporalAndThermal[12]; // x = cosTemporal, y = sinTemporal, z = scaledTempAmp*cosTemp, w = scaledTempAmp*sinTemp
    float4 waveModeDirectionAndBand[12];   // x = dirE, y = dirN, z = bandKind (0=D3,1=D2,2=D1), w = 0
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceInitializeUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<SurfaceInitializeUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const float kPi = 3.14159265358979323846;

float smoothCosineTaper(float radiusMeters, float startMeters, float endMeters) {
    if (radiusMeters <= startMeters) {
        return 1.0;
    }
    if (radiusMeters >= endMeters) {
        return 0.0;
    }
    const float t = (radiusMeters - startMeters) / (endMeters - startMeters);
    return 0.5 * (1.0 + cos(t * kPi));
}

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const float cellSpacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float centerEastMeters = (float(eastIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
    const float centerNorthMeters = (float(northIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;

    const uint patchTriangleCount = uint(uniforms.planetPatchParameters.x + 0.5);
    const float planetRadiusMeters = max(uniforms.planetPatchParameters.y, 1.0);
    const bool differentiationActive = (uniforms.planetPatchParameters.w > 0.5);

    const uint rawThermoMaterialIndex = clamp(uint(uniforms.fallbackEnthalpyAndMaterial.z + 0.5), 0u, 127u);
    const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(rawThermoMaterialIndex, materialTable);
    const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
    const float initMinimumEnthalpy = uniforms.enthalpyBoundsAndScale.x;
    const float effectiveFloorEnthalpy = uniforms.enthalpyBoundsAndScale.y;
    const float maximumEnthalpy = uniforms.enthalpyBoundsAndScale.z;

    SurfaceDelaunaySample cellSample;
    if (patchTriangleCount > 0u) {
        cellSample = samplePlanetDelaunayPatchCommon(
            planetPatchTriangles, patchTriangleCount, centerEastMeters, centerNorthMeters, planetRadiusMeters
        );
    } else {
        cellSample.bedrockElevationMeters = 0.0;
        cellSample.thermalColumnDepthMeters = max(uniforms.fallbackEnthalpyAndMaterial.w, 1.0e-3);
        cellSample.baseTheta = uniforms.fallbackEnthalpyAndMaterial.x;
        cellSample.residualTheta = uniforms.fallbackEnthalpyAndMaterial.y;
        cellSample.chemicalCrustMeters = 0.0;
        cellSample.felsicFraction = 0.0;
        cellSample.basaltSlot = -1.0;
        cellSample.graniteSlot = -1.0;
        cellSample.differentiationActive = false;
    }

    const float rawBaseEnthalpy = cellSample.baseTheta + cellSample.residualTheta;
    const float baseEnthalpy = clamp(rawBaseEnthalpy, effectiveFloorEnthalpy, maximumEnthalpy);
    const bool baseWasClamped = (rawBaseEnthalpy < effectiveFloorEnthalpy) || (rawBaseEnthalpy > maximumEnthalpy);

    float baseTemp = 0.0;
    float baseSolidFraction = 0.0;
    uint baseMaterialIndex = thermoMaterialIndex;
    bool baseIsLocked = false;
    equilibratePhaseFromEnthalpy(
        baseEnthalpy,
        thermoMaterial,
        thermoMaterialIndex,
        baseTemp,
        baseSolidFraction,
        baseMaterialIndex,
        baseIsLocked
    );

    const float localWaveMobileScale = computeMobileLiquidFraction(baseSolidFraction);
    const float crustMaturityScale =
        (differentiationActive && cellSample.differentiationActive)
            ? clamp(cellSample.chemicalCrustMeters / 200.0, 0.0, 1.0)
            : 0.0;
    const float solidCrustReliefScale = (1.0 - localWaveMobileScale) * crustMaturityScale;
    float resolvedBedrockMeters = cellSample.bedrockElevationMeters;
    if (solidCrustReliefScale > 0.0) {
        resolvedBedrockMeters += solidCrustReliefScale * evaluateGlobalCrustReliefCommon(
            centerEastMeters,
            centerNorthMeters,
            planetRadiusMeters,
            uniforms.crustReliefWaveVectorAndPhase,
            uniforms.crustReliefAmplitudes03,
            uniforms.crustReliefAmplitudes47
        );
    }

    float resolvedDepthMeters = referenceDepthMeters;
    float resolvedVelocityEast = 0.0;
    float resolvedVelocityNorth = 0.0;
    float clampedWaveEnergy = 0.0;

    if (localWaveMobileScale > 0.0) {
        // Point-symmetric mirror sample guarantees exact 0.000 m^3 wave volume and exact 0.000 enthalpy
        // anomaly across every domain and every non-overlapping ring in a single GPU pass (#108, #112).
        float mirrorBaseEnthalpy = baseEnthalpy;
        float mirrorMobileScale = localWaveMobileScale;
        if (patchTriangleCount > 0u) {
            const SurfaceDelaunaySample mirrorSample = samplePlanetDelaunayPatchCommon(
                planetPatchTriangles, patchTriangleCount, -centerEastMeters, -centerNorthMeters, planetRadiusMeters
            );
            mirrorBaseEnthalpy = clamp(
                mirrorSample.baseTheta + mirrorSample.residualTheta,
                effectiveFloorEnthalpy,
                maximumEnthalpy
            );
            float mirrorTemp = 0.0;
            float mirrorSolid = 0.0;
            uint mirrorMat = thermoMaterialIndex;
            bool mirrorLocked = false;
            equilibratePhaseFromEnthalpy(
                mirrorBaseEnthalpy,
                thermoMaterial,
                thermoMaterialIndex,
                mirrorTemp,
                mirrorSolid,
                mirrorMat,
                mirrorLocked
            );
            mirrorMobileScale = computeMobileLiquidFraction(mirrorSolid);
        }

        const float symmetricMobileScale = min(localWaveMobileScale, mirrorMobileScale);
        if (symmetricMobileScale > 0.0) {
            const float radialMaxMeters = max(abs(centerEastMeters), abs(centerNorthMeters));
            const float bandD3Taper = smoothCosineTaper(radialMaxMeters, 11000.0, 15500.0);
            const float bandD2Taper = (domainIndex < 3u) ? smoothCosineTaper(radialMaxMeters, 1450.0, 1950.0) : 0.0;
            const float bandD1Taper = (domainIndex < 2u) ? smoothCosineTaper(radialMaxMeters, 175.0, 240.0) : 0.0;

            float surfaceElevationAnomalyMeters = 0.0;
            float oddThermalWaveKelvin = 0.0;
            for (uint modeIndex = 0u; modeIndex < 12u; ++modeIndex) {
                const float4 kAmp = uniforms.waveModeKAndAmplitude[modeIndex];
                if (kAmp.z <= 0.0) {
                    continue;
                }
                const float4 dirBand = uniforms.waveModeDirectionAndBand[modeIndex];
                float modeSupportWeight = bandD3Taper;
                if (dirBand.z > 1.5) {
                    if (domainIndex >= 2u) continue;
                    modeSupportWeight = bandD1Taper;
                } else if (dirBand.z > 0.5) {
                    if (domainIndex >= 3u) continue;
                    modeSupportWeight = bandD2Taper;
                }
                if (modeSupportWeight <= 0.0) {
                    continue;
                }

                const float4 temporalThermal = uniforms.waveModeTemporalAndThermal[modeIndex];
                const float spatialDot = kAmp.x * centerEastMeters + kAmp.y * centerNorthMeters;
                const float spatialDotPerp = -kAmp.y * centerEastMeters + kAmp.x * centerNorthMeters;
                // Guarantee bit-exact odd symmetry sin(-x) == -sin(x) across GPU SFU backends (#129).
                const float sinSpatial = (spatialDot < 0.0) ? -sin(-spatialDot) : sin(spatialDot);
                const float sinSpatialPerp = (spatialDotPerp < 0.0) ? -sin(-spatialDotPerp) : sin(spatialDotPerp);
                const float ampWeight = kAmp.z * modeSupportWeight * symmetricMobileScale;
                const float compA = ampWeight * temporalThermal.x * sinSpatial;
                const float compB = ampWeight * temporalThermal.y * sinSpatialPerp;
                surfaceElevationAnomalyMeters += compA + compB;

                const float orbitalScale = localWaveMobileScale * kAmp.w;
                resolvedVelocityEast += orbitalScale * (compA * dirBand.x - compB * dirBand.y);
                resolvedVelocityNorth += orbitalScale * (compA * dirBand.y + compB * dirBand.x);
                oddThermalWaveKelvin +=
                    symmetricMobileScale * modeSupportWeight *
                    (temporalThermal.z * sinSpatial + temporalThermal.w * sinSpatialPerp);
            }

            // Quantize the symmetric wave elevation anomaly to an exact integer multiple of ULP(referenceDepthMeters)
            // so R + eta (binade [2^k, 2^{k+1})) and R - eta (binade [2^{k-1}, 2^k)) are both exactly representable
            // with zero power-of-two binade rounding walk across antipodal pairs on Metal, D3D12, and Vulkan (#129).
            const int referenceDepthExponentBits = int((asuint(max(referenceDepthMeters, 1.0e-3)) >> 23u) & 255u);
            const float depthQuantumMeters = asfloat(uint(max(referenceDepthExponentBits - 23, 1)) << 23u);
            const float symmetricElevationLimitMeters = 0.75 * referenceDepthMeters;
            const float clampedElevationAnomalyMeters =
                clamp(surfaceElevationAnomalyMeters, -symmetricElevationLimitMeters, symmetricElevationLimitMeters);
            const float quantizedElevationAnomalyMeters =
                round(clampedElevationAnomalyMeters / depthQuantumMeters) * depthQuantumMeters;
            resolvedDepthMeters = referenceDepthMeters + quantizedElevationAnomalyMeters;
            const float mirrorDepthMeters = referenceDepthMeters - quantizedElevationAnomalyMeters;
            const float minPairDepth = min(resolvedDepthMeters, mirrorDepthMeters);
            const float cellAnomalyFloor =
                (baseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
            const float mirrorAnomalyFloor =
                (mirrorBaseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
            const float cellHeadroom = min(max(0.0, maximumEnthalpy - baseEnthalpy), max(0.0, baseEnthalpy - cellAnomalyFloor));
            const float mirrorHeadroom =
                min(max(0.0, maximumEnthalpy - mirrorBaseEnthalpy), max(0.0, mirrorBaseEnthalpy - mirrorAnomalyFloor));
            const float maxPairEnergy = min(cellHeadroom, mirrorHeadroom) * minPairDepth;
            clampedWaveEnergy = clamp(referenceDepthMeters * oddThermalWaveKelvin, -maxPairEnergy, maxPairEnergy);
        }
    }

    const float cellAnomalyFloor =
        (baseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
    const float deltaTheta = clampedWaveEnergy / max(resolvedDepthMeters, 1.0e-3);
    const float correctedEnthalpy = clamp(baseEnthalpy + deltaTheta, cellAnomalyFloor, maximumEnthalpy);

    float finalTemperature = baseTemp;
    float finalSolidFraction = baseSolidFraction;
    uint finalMaterialIndex = baseMaterialIndex;
    bool finalIsLocked = baseIsLocked;
    if (abs(deltaTheta) > 0.0) {
        equilibratePhaseFromEnthalpy(
            correctedEnthalpy,
            thermoMaterial,
            thermoMaterialIndex,
            finalTemperature,
            finalSolidFraction,
            finalMaterialIndex,
            finalIsLocked
        );
    }
    finalMaterialIndex = resolveDifferentiatedSolidSlotCommon(finalMaterialIndex, finalIsLocked, cellSample);

    const float finalMobileFraction = computeMobileLiquidFraction(finalSolidFraction);
    float depthEnthalpyHigh = 0.0;
    float depthEnthalpyLow = 0.0;
    if (baseWasClamped) {
        computeDoubleSingleProductPlusResidual(
            resolvedDepthMeters, correctedEnthalpy, 0.0, depthEnthalpyHigh, depthEnthalpyLow
        );
    } else {
        computeDoubleSingleProductPlusResidual(
            resolvedDepthMeters,
            cellSample.baseTheta,
            resolvedDepthMeters * cellSample.residualTheta + clampedWaveEnergy,
            depthEnthalpyHigh,
            depthEnthalpyLow
        );
    }

    SurfaceCellState outState;
    outState.depthMomentumTemperature = float4(
        resolvedDepthMeters,
        resolvedDepthMeters * resolvedVelocityEast * finalMobileFraction,
        resolvedDepthMeters * resolvedVelocityNorth * finalMobileFraction,
        finalTemperature
    );
    outState.enthalpyAndRates = float4(
        depthEnthalpyHigh,
        0.0,
        0.0,
        finalSolidFraction
    );
    outState.substrateAndMaterial = float4(
        resolvedBedrockMeters,
        float(finalMaterialIndex),
        0.0,
        0.0
    );
    outState.precisionAndThermodynamics = float4(
        depthEnthalpyLow,
        0.0,
        float(thermoMaterialIndex),
        cellSample.thermalColumnDepthMeters
    );

    const uint cellFlatIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    surfaceStatesOutput[cellFlatIndex] = outState;
}
