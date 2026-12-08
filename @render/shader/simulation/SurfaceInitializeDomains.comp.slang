// GPU-authoritative single-pass 4-domain surface initializer sharing exact PhaseEquilibriumCommon and
// evaluateAuthoritativeBaseSurfaceSampleCommon rules with SurfaceContinuumShift.comp (#112, #113, #129).
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/math/DoubleSingleProductPlusResidual.slang"
#include "simulation/surface/planetPatch/AuthoritativeBaseSurfaceSample.slang"
#include "simulation/surface/planetPatch/EvaluateAuthoritativeBaseSurface.slang"
#include "simulation/surface/planetPatch/PlanetDelaunayTriangle.slang"
#include "simulation/surface/planetPatch/SamplePlanetDelaunayPatch.slang"
#include "simulation/SurfaceCellState.slang"

struct SurfaceInitializeUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 fallbackEnthalpyAndMaterial;    // x = fallbackThetaHigh, y = fallbackThetaLow, z = thermodynamicMaterialIndex, w = fallbackThermalDepth
    float4 enthalpyBoundsAndScale;         // x = minimumEnthalpy, y = effectiveFloorEnthalpy, z = maximumEnthalpy, w = reserved
    float4 planetPatchParameters;          // x = triangleCount, y = planetRadiusMeters, z = referenceFluidDepthMeters, w = differentiationFlag
    float4 crustReliefWaveVectorAndPhase[8];
    float4 crustReliefAmplitudes03;
    float4 crustReliefAmplitudes47;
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

    const uint rawThermodynamicMaterialIndex = clamp(uint(uniforms.fallbackEnthalpyAndMaterial.z + 0.5), 0u, 127u);
    const uint thermodynamicMaterialIndex =
        resolveThermodynamicMaterialIndex(rawThermodynamicMaterialIndex, materialTable);
    const GpuMaterialParameters thermodynamicMaterial = materialTable[thermodynamicMaterialIndex];
    const float effectiveFloorEnthalpy = uniforms.enthalpyBoundsAndScale.y;
    const float maximumEnthalpy = uniforms.enthalpyBoundsAndScale.z;

    float resolvedBedrockMeters = 0.0;
    float resolvedThermalColumnDepthMeters = uniforms.fallbackEnthalpyAndMaterial.w;
    float finalTemperatureKelvin = 0.0;
    float finalSolidFraction = 0.0;
    float2 localColumnMomentum = float2(0.0, 0.0);
    uint finalMaterialIndex = thermodynamicMaterialIndex;
    float depthEnthalpyHigh = 0.0;
    float depthEnthalpyLow = 0.0;

    if (patchTriangleCount > 0u) {
        const AuthoritativeBaseSurfaceSample baseSample = evaluateAuthoritativeBaseSurfaceSampleCommon(
            planetPatchTriangles,
            patchTriangleCount,
            centerEastMeters,
            centerNorthMeters,
            planetRadiusMeters,
            materialTable,
            thermodynamicMaterial,
            thermodynamicMaterialIndex,
            effectiveFloorEnthalpy,
            maximumEnthalpy,
            differentiationActive,
            uniforms.crustReliefWaveVectorAndPhase,
            uniforms.crustReliefAmplitudes03,
            uniforms.crustReliefAmplitudes47,
            0xFFFFFFFFu
        );
        resolvedBedrockMeters = baseSample.bedrockElevationMeters;
        resolvedThermalColumnDepthMeters = baseSample.thermalColumnDepthMeters;
        finalTemperatureKelvin = baseSample.temperatureKelvin;
        finalSolidFraction = baseSample.solidFraction;
        finalMaterialIndex = baseSample.materialIndex;
        localColumnMomentum = computeAuthoritativeBaseSurfaceColumnMomentum(
            planetPatchTriangles, baseSample, referenceDepthMeters
        );
        if (baseSample.wasClamped) {
            computeDoubleSingleProductPlusResidual(
                referenceDepthMeters,
                baseSample.clampedSpecificEnthalpy,
                0.0,
                depthEnthalpyHigh,
                depthEnthalpyLow
            );
        } else {
            computeDoubleSingleProductPlusResidual(
                referenceDepthMeters,
                baseSample.baseTheta,
                referenceDepthMeters * baseSample.residualTheta,
                depthEnthalpyHigh,
                depthEnthalpyLow
            );
        }
    } else {
        const float fallbackBaseTheta = uniforms.fallbackEnthalpyAndMaterial.x;
        const float fallbackResidualTheta = uniforms.fallbackEnthalpyAndMaterial.y;
        const float rawSpecificEnthalpy = fallbackBaseTheta + fallbackResidualTheta;
        const float clampedSpecificEnthalpy = clamp(rawSpecificEnthalpy, effectiveFloorEnthalpy, maximumEnthalpy);
        const bool wasClamped =
            (rawSpecificEnthalpy < effectiveFloorEnthalpy) || (rawSpecificEnthalpy > maximumEnthalpy);
        bool isRheologicallyLocked = false;
        equilibratePhaseFromEnthalpy(
            clampedSpecificEnthalpy,
            thermodynamicMaterial,
            thermodynamicMaterialIndex,
            finalTemperatureKelvin,
            finalSolidFraction,
            finalMaterialIndex,
            isRheologicallyLocked
        );
        if (wasClamped) {
            computeDoubleSingleProductPlusResidual(
                referenceDepthMeters,
                clampedSpecificEnthalpy,
                0.0,
                depthEnthalpyHigh,
                depthEnthalpyLow
            );
        } else {
            computeDoubleSingleProductPlusResidual(
                referenceDepthMeters,
                fallbackBaseTheta,
                referenceDepthMeters * fallbackResidualTheta,
                depthEnthalpyHigh,
                depthEnthalpyLow
            );
        }
    }

    SurfaceCellState outputState;
    outputState.depthMomentumTemperature = float4(
        referenceDepthMeters,
        localColumnMomentum,
        finalTemperatureKelvin
    );
    outputState.enthalpyAndRates = float4(
        depthEnthalpyHigh,
        0.0,
        0.0,
        finalSolidFraction
    );
    outputState.substrateAndMaterial = float4(
        resolvedBedrockMeters,
        float(finalMaterialIndex),
        0.0,
        0.0
    );
    outputState.precisionAndThermodynamics = float4(
        depthEnthalpyLow,
        0.0,
        float(thermodynamicMaterialIndex),
        resolvedThermalColumnDepthMeters
    );

    const uint cellFlatIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    outputState.cumulativeGeothermalDepthEnthalpy = float2(0.0);
    surfaceStatesOutput[cellFlatIndex] = outputState;
}
