// Cohesive watertight dual-Delaunay planetary vertex shader supporting:
// 1. Adaptive N=48 / N=4 / N=2 / N=1 1:1 surface-to-space horizon sphere (#107, #108),
// 2. Smooth subdivided watertight 3D Orbital Globe preview with continuous topographic slope normals, smooth material albedo & GPU-only diagnostic overlays (#97),
// 3. A three-strip equirectangular flat map. All views use the same vertex format and cell attributes (406 lines).
#include "simulation/PlanetMantleLayerState.slang"
#include "simulation/SurfaceColumnElevation.slang"
#include "simulation/PhaseEquilibriumCommon.slang"
#include "world/PlanetGlobeGeometry.slang"
#include "world/WorldSurfaceVertex.slang"

float readCrustAgeSecondsForOverlay(PlanetMantleLayerState layer) {
    return float(layer.crustAgeWholeSecondsHigh) * 4294967296.0 +
        (float(layer.crustAgeLowWords.x) + float(layer.crustAgeLowWords.y) * (1.0 / 4294967296.0));
}

struct GlobeVertexUniforms {
    float4x4 viewProjectionMatrix;
    float4 globeParameters;          // x = globeRadius, y = referenceDepthMeters, z = radialReliefScale, w = primaryThermoMatIndex (horizon)
    float4 surfaceAnchorEastAndMode; // xyz = anchor east ECEF, w = isSurfaceHorizonMode [0/1+]
    float4 surfaceAnchorUpAndRadius; // xyz = anchor up ECEF, w = planetRadiusMeters
    float4 surfaceAnchorNorthAndBias;// xyz = anchor north ECEF, w = horizonRadialBiasMeters
    float4 flatMapParams;            // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = stripLonOffsetRad
    float4 flatMapScale;             // xy = map scale, z = orbital subdivision multiplier, w = horizon parent blend
    float4 diagnosticOverlayParameters;  // x = overlayModeIndex, y = initialMantleTemperatureKelvin, z = upperMantleReferenceTemperatureKelvin, w = crustAgeScaleYears
    float4 diagnosticOverlayScaleLimits; // x = maxChemicalCrustMeters, y = maxLithosphereMeters, z = felsicDensity, w = mantleDensity
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<GlobeVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<PlanetGlobeVertex> globeVertices : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t1, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t2, space0);
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStates : register(t3, space0);
#else
ConstantBuffer<GlobeVertexUniforms> uniforms;
StructuredBuffer<PlanetGlobeVertex> globeVertices;
StructuredBuffer<PlanetCellState> planetCellStates;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStates;
#endif

static const float kPi = 3.14159265358979323846;

float3 computeHorizonLocalPosition(
    float3 direction,
    float elevationMeters,
    float planetRadiusMeters,
    float3 anchorEast,
    float3 anchorUp,
    float3 anchorNorth
) {
    // Cancellation-free transform from the ECEF sphere to local ENU (+X east, +Y up, +Z south).
    const float eastComponent = dot(direction, anchorEast);
    const float northComponent = dot(direction, anchorNorth);
    const float upComponent = dot(direction, anchorUp);
    const float radialDrop = upComponent >= 0.0
        ? -(eastComponent * eastComponent + northComponent * northComponent) / (1.0 + upComponent)
        : upComponent - 1.0;
    const float fullRadiusMeters = planetRadiusMeters + elevationMeters;
    return float3(
        fullRadiusMeters * eastComponent,
        planetRadiusMeters * radialDrop + elevationMeters * upComponent,
        -fullRadiusMeters * northComponent
    );
}

float3 computeHorizonLocalNormal(
    float3 direction,
    float3 slopePerturbation,
    float3 anchorEast,
    float3 anchorUp,
    float3 anchorNorth
) {
    const float3 slopedDirection = normalize(direction + slopePerturbation);
    return normalize(float3(
        dot(slopedDirection, anchorEast), dot(slopedDirection, anchorUp), -dot(slopedDirection, anchorNorth)
    ));
}

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const float horizonSubdivMode = uniforms.surfaceAnchorEastAndMode.w;
    const bool isSurfaceHorizonMode = (horizonSubdivMode > 0.5);
    if (isSurfaceHorizonMode) {
        // Adaptive watertight dual Delaunay planet sphere: 2304x (N=48, <=0.13 m chord sag) in the near collar
        // around D3, 16x (N=4) in mid-field Tier 0, 4x (N=2) at 60-400 km, and 1x full 360-degree sphere (>400 km, #107, #108).
        const uint subdivN = max(uint(round(sqrt(max(horizonSubdivMode, 1.0)))), 1u);
        const uint verticesPerBaseTriangle = 3u * subdivN * subdivN;
        const uint subTriangleVertex = vertexIdentifier % verticesPerBaseTriangle;
        const uint baseTriangleVertex = (vertexIdentifier / verticesPerBaseTriangle) * 3u;
        uint iu = 0u;
        uint iv = 0u;
        decodeBarycentricSubdivisionVertex(subTriangleVertex, subdivN, iu, iv);

        const PlanetGlobeVertex v0 = globeVertices[baseTriangleVertex + 0u];
        const PlanetGlobeVertex v1 = globeVertices[baseTriangleVertex + 1u];
        const PlanetGlobeVertex v2 = globeVertices[baseTriangleVertex + 2u];

        const uint iw = subdivN - iu - iv;
        const float invN = 1.0 / float(subdivN);
        const float w0 = float(iw) * invN;
        const float w1 = float(iu) * invN;
        const float w2 = float(iv) * invN;

        const float3 d0 = v0.directionAndFlatMapLongitude.xyz;
        const float3 d1 = v1.directionAndFlatMapLongitude.xyz;
        const float3 d2 = v2.directionAndFlatMapLongitude.xyz;
        float3 weightedDirection = float3(0.0, 0.0, 0.0);
        if (iw > 0u) weightedDirection += w0 * d0;
        if (iu > 0u) weightedDirection += w1 * d1;
        if (iv > 0u) weightedDirection += w2 * d2;
        const float inverseDirectionLength = rsqrt(dot(weightedDirection, weightedDirection));
        const float3 unitDirection = weightedDirection * inverseDirectionLength;

        const uint cellIndex0 = v0.cellIndex;
        const uint cellIndex1 = v1.cellIndex;
        const uint cellIndex2 = v2.cellIndex;
        const PlanetCellState s0 = planetCellStates[cellIndex0];
        const PlanetCellState s1 = planetCellStates[cellIndex1];
        const PlanetCellState s2 = planetCellStates[cellIndex2];

        const float refDepth = uniforms.globeParameters.y;
        const float elev0 = computePlanetarySurfaceColumnElevationMeters(
            s0.substrateAndMaterial.x, s0.depthAndMomentum.x, refDepth
        );
        const float elev1 = computePlanetarySurfaceColumnElevationMeters(
            s1.substrateAndMaterial.x, s1.depthAndMomentum.x, refDepth
        );
        const float elev2 = computePlanetarySurfaceColumnElevationMeters(
            s2.substrateAndMaterial.x, s2.depthAndMomentum.x, refDepth
        );

        float elevationOffset = 0.0;
        float interpolatedDepthMeters = 0.0;
        float interpolatedColumnEnthalpy = 0.0;
        if (iw > 0u) {
            elevationOffset += w0 * elev0;
            interpolatedDepthMeters += w0 * s0.depthAndMomentum.x;
            interpolatedColumnEnthalpy += w0 * (s0.thermalAndRates.x + s0.doubleSingleLow.x);
        }
        if (iu > 0u) {
            elevationOffset += w1 * elev1;
            interpolatedDepthMeters += w1 * s1.depthAndMomentum.x;
            interpolatedColumnEnthalpy += w1 * (s1.thermalAndRates.x + s1.doubleSingleLow.x);
        }
        if (iv > 0u) {
            elevationOffset += w2 * elev2;
            interpolatedDepthMeters += w2 * s2.depthAndMomentum.x;
            interpolatedColumnEnthalpy += w2 * (s2.thermalAndRates.x + s2.doubleSingleLow.x);
        }

        const float3 anchorEast = uniforms.surfaceAnchorEastAndMode.xyz;
        const float3 anchorUp = uniforms.surfaceAnchorUpAndRadius.xyz;
        const float3 anchorNorth = uniforms.surfaceAnchorNorthAndBias.xyz;
        const float planetRadiusMeters = uniforms.surfaceAnchorUpAndRadius.w;
        const float totalElevationMeters = elevationOffset + uniforms.surfaceAnchorNorthAndBias.w;

        float3 localPosition = computeHorizonLocalPosition(
            unitDirection, totalElevationMeters, planetRadiusMeters, anchorEast, anchorUp, anchorNorth
        );

        // Zero-facet topographic slope normal perturbation from real Delaunay vertex relief (#108):
        const float3 e10 = d1 - d0;
        const float3 e20 = d2 - d0;
        const float3 flatTriNormal = normalize(cross(e10, e20));
        const float3 slopedTriNormal = normalize(cross(
            planetRadiusMeters * e10 + (elev1 - elev0) * flatTriNormal,
            planetRadiusMeters * e20 + (elev2 - elev0) * flatTriNormal
        ));
        const float3 slopePerturbation = slopedTriNormal - flatTriNormal;
        float3 localNormal = computeHorizonLocalNormal(unitDirection, slopePerturbation, anchorEast, anchorUp, anchorNorth);

        // Carry the radial position coefficients through tessellation, using the same basis
        // for Delaunay weights and both column quantities until the fragment divides them.
        const float homogeneousScale = (planetRadiusMeters + totalElevationMeters) * inverseDirectionLength;
        float columnEnthalpy = interpolatedColumnEnthalpy * homogeneousScale;
        float4 columnWeightsAndDepth = float4(w0, w1, w2, interpolatedDepthMeters) * homogeneousScale;

        const float parentBlend = uniforms.flatMapScale.w;
        if (parentBlend > 0.0 && subdivN == 2u && iw < subdivN && iu < subdivN && iv < subdivN) {
            // The N=2 interior vertices are edge midpoints. Move each onto the rendered
            // parent chord, including the endpoint relief, and interpolate the parent varyings.
            const float3 firstCorner = iw > 0u ? d0 : d1;
            const float3 secondCorner = iv > 0u ? d2 : d1;
            const float firstInverseLength = rsqrt(dot(firstCorner, firstCorner));
            const float secondInverseLength = rsqrt(dot(secondCorner, secondCorner));
            const float3 firstCornerDirection = firstCorner * firstInverseLength;
            const float3 secondCornerDirection = secondCorner * secondInverseLength;
            const float radialBiasMeters = uniforms.surfaceAnchorNorthAndBias.w;
            const float firstCornerElevationMeters = (iw > 0u ? elev0 : elev1) + radialBiasMeters;
            const float secondCornerElevationMeters = (iv > 0u ? elev2 : elev1) + radialBiasMeters;
            const float3 firstCornerPosition = computeHorizonLocalPosition(
                firstCornerDirection, firstCornerElevationMeters, planetRadiusMeters, anchorEast, anchorUp, anchorNorth
            );
            const float3 secondCornerPosition = computeHorizonLocalPosition(
                secondCornerDirection, secondCornerElevationMeters, planetRadiusMeters, anchorEast, anchorUp, anchorNorth
            );
            localPosition = lerp(localPosition, 0.5 * (firstCornerPosition + secondCornerPosition), parentBlend);
            const float3 firstCornerNormal = computeHorizonLocalNormal(
                firstCornerDirection, slopePerturbation, anchorEast, anchorUp, anchorNorth
            );
            const float3 secondCornerNormal = computeHorizonLocalNormal(
                secondCornerDirection, slopePerturbation, anchorEast, anchorUp, anchorNorth
            );
            localNormal = lerp(localNormal, 0.5 * (firstCornerNormal + secondCornerNormal), parentBlend);

            const float3 parentRadii = planetRadiusMeters + (float3(elev0, elev1, elev2) + radialBiasMeters);
            const float3 parentInverseLengths = float3(firstInverseLength,
                iw > 0u ? secondInverseLength : firstInverseLength, secondInverseLength);
            const float3 parentWeights = float3(w0, w1, w2) * (parentRadii * parentInverseLengths);
            const float parentDepth = dot(parentWeights, float3(s0.depthAndMomentum.x, s1.depthAndMomentum.x, s2.depthAndMomentum.x));
            const float parentEnthalpy = dot(parentWeights, float3(
                s0.thermalAndRates.x + s0.doubleSingleLow.x,
                s1.thermalAndRates.x + s1.doubleSingleLow.x,
                s2.thermalAndRates.x + s2.doubleSingleLow.x
            ));
            columnWeightsAndDepth = lerp(columnWeightsAndDepth, float4(parentWeights, parentDepth), parentBlend);
            columnEnthalpy = lerp(columnEnthalpy, parentEnthalpy, parentBlend);
        }

        VertexOutput output;
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(localPosition, 1.0));
        output.normalDirection = localNormal;
        output.temperatureKelvinOrHorizonColumnEnthalpy = columnEnthalpy;
        output.elevationOffsetMeters = elevationOffset;
        output.materialTableIndex = uniforms.globeParameters.w;
        output.ambientOcclusionFactor = 1.0;
        output.cellCoordinate = float2(localPosition.x, -localPosition.z);
        output.smoothSurfaceFactor = 1.0;
        output.surfaceLocalPosition = localPosition;
        output.orbitalOpticsOrHorizonWeightsAndDepth = columnWeightsAndDepth;
        output.packedHorizonMaterialIndicesOrSurfaceFaceSlot = packHorizonMaterialIndices(
            float3(s0.substrateAndMaterial.z, s1.substrateAndMaterial.z, s2.substrateAndMaterial.z)
        );
        return output;
    }

    // Watertight shared-vertex dual Delaunay Orbital Globe (N=2 subdivided smooth sphere) & 2:1 Flat Map.
    const bool isFlatMap = (uniforms.flatMapParams.x > 0.5);
    const uint subdivN = isFlatMap ? 1u : max(uint(round(sqrt(max(uniforms.flatMapScale.z, 1.0)))), 1u);
    uint baseTriangleVertex;
    uint secondCornerCoordinate = 0u;
    uint thirdCornerCoordinate = 0u;
    float2 flatMapPositionRadians = float2(0.0);
    if (isFlatMap) {
        const PlanetGlobeVertex vertex = globeVertices[vertexIdentifier];
        baseTriangleVertex = vertex.sourceTriangleFirstVertex;
        secondCornerCoordinate = vertex.sourceTriangleCorner == 1u ? 1u : 0u;
        thirdCornerCoordinate = vertex.sourceTriangleCorner == 2u ? 1u : 0u;
        flatMapPositionRadians = float2(vertex.directionAndFlatMapLongitude.w, vertex.flatMapLatitudeRadians);
    } else {
        const uint verticesPerBaseTriangle = 3u * subdivN * subdivN;
        baseTriangleVertex = (vertexIdentifier / verticesPerBaseTriangle) * 3u;
        decodeBarycentricSubdivisionVertex(vertexIdentifier % verticesPerBaseTriangle, subdivN, secondCornerCoordinate, thirdCornerCoordinate);
    }

    const PlanetGlobeVertex v0 = globeVertices[baseTriangleVertex + 0u];
    const PlanetGlobeVertex v1 = globeVertices[baseTriangleVertex + 1u];
    const PlanetGlobeVertex v2 = globeVertices[baseTriangleVertex + 2u];

    const uint firstCornerCoordinate = subdivN - secondCornerCoordinate - thirdCornerCoordinate;
    const float invN = 1.0 / float(subdivN);
    const float w0 = float(firstCornerCoordinate) * invN;
    const float w1 = float(secondCornerCoordinate) * invN;
    const float w2 = float(thirdCornerCoordinate) * invN;

    const float3 d0 = v0.directionAndFlatMapLongitude.xyz;
    const float3 d1 = v1.directionAndFlatMapLongitude.xyz;
    const float3 d2 = v2.directionAndFlatMapLongitude.xyz;
    const float3 unitDirection = normalize(w0 * d0 + w1 * d1 + w2 * d2);

    const uint cellIndex0 = v0.cellIndex;
    const uint cellIndex1 = v1.cellIndex;
    const uint cellIndex2 = v2.cellIndex;
    const PlanetCellState s0 = planetCellStates[cellIndex0];
    const PlanetCellState s1 = planetCellStates[cellIndex1];
    const PlanetCellState s2 = planetCellStates[cellIndex2];

    const float refDepth = uniforms.globeParameters.y;
    const float elev0 = computePlanetGlobeElevationOffsetMeters(s0, refDepth);
    const float elev1 = computePlanetGlobeElevationOffsetMeters(s1, refDepth);
    const float elev2 = computePlanetGlobeElevationOffsetMeters(s2, refDepth);
    const float elevationOffset = w0 * elev0 + w1 * elev1 + w2 * elev2;
    const float temperatureKelvin =
        w0 * s0.thermalAndRates.y + w1 * s1.thermalAndRates.y + w2 * s2.thermalAndRates.y;

    const uint overlayModeIndex = uint(uniforms.diagnosticOverlayParameters.x + 0.5);
    float4 vertexColorOrDiagnostic = float4(0.0, 0.0, 0.0, 0.0);
    if (overlayModeIndex == 0u) {
        const GpuMaterialParameters m0 = materialTable[min(uint(s0.substrateAndMaterial.z + 0.5), 127u)];
        const GpuMaterialParameters m1 = materialTable[min(uint(s1.substrateAndMaterial.z + 0.5), 127u)];
        const GpuMaterialParameters m2 = materialTable[min(uint(s2.substrateAndMaterial.z + 0.5), 127u)];
        vertexColorOrDiagnostic =
            w0 * m0.opticalSurfaceAndEmission +
            w1 * m1.opticalSurfaceAndEmission +
            w2 * m2.opticalSurfaceAndEmission;
    } else {
        float diagnosticScalar = 0.0;
        if (overlayModeIndex == 1u) {
            // Crust & mechanical lithosphere thickness (authoritative GPU chemical crust + lithosphere).
            const PlanetMantleLayerState mantleLayer0 = planetMantleLayerStates[cellIndex0];
            const PlanetMantleLayerState mantleLayer1 = planetMantleLayerStates[cellIndex1];
            const PlanetMantleLayerState mantleLayer2 = planetMantleLayerStates[cellIndex2];
            const float chemicalCrustMeters =
                w0 * mantleLayer0.chemicalCrustAndFelsicFraction.x +
                w1 * mantleLayer1.chemicalCrustAndFelsicFraction.x +
                w2 * mantleLayer2.chemicalCrustAndFelsicFraction.x;
            const float lithosphereMeters =
                w0 * mantleLayer0.lithosphereThicknessMeters +
                w1 * mantleLayer1.lithosphereThicknessMeters +
                w2 * mantleLayer2.lithosphereThicknessMeters;
            const float chemicalFraction = sqrt(
                clamp(chemicalCrustMeters / max(uniforms.diagnosticOverlayScaleLimits.x, 1.0), 0.0, 1.0)
            );
            const float lithosphereFraction = sqrt(
                clamp(lithosphereMeters / max(uniforms.diagnosticOverlayScaleLimits.y, 1.0), 0.0, 1.0)
            );
            diagnosticScalar = saturate(0.75 * chemicalFraction + 0.25 * lithosphereFraction);
        } else if (overlayModeIndex == 2u) {
            // Coupled surface temperature & upper-mantle thermal anomaly (reads planetCellStates only).
            const float mantleDelta0 = s0.interiorThermalState.x + s0.interiorThermalState.y;
            const float mantleDelta1 = s1.interiorThermalState.x + s1.interiorThermalState.y;
            const float mantleDelta2 = s2.interiorThermalState.x + s2.interiorThermalState.y;
            const float upperMantleTemperatureKelvin =
                uniforms.diagnosticOverlayParameters.y +
                (w0 * mantleDelta0 + w1 * mantleDelta1 + w2 * mantleDelta2);
            const float surfaceNormalized = saturate((temperatureKelvin - 200.0) / 2200.0);
            const float mantleAnomalyNormalized = saturate(
                ((upperMantleTemperatureKelvin - uniforms.diagnosticOverlayParameters.z) + 250.0) / 700.0
            );
            diagnosticScalar = saturate(0.65 * surfaceNormalized + 0.35 * mantleAnomalyNormalized);
        } else if (overlayModeIndex == 3u) {
            // Crustal / lithospheric bulk density [kg/m^3].
            const PlanetMantleLayerState mantleLayer0 = planetMantleLayerStates[cellIndex0];
            const PlanetMantleLayerState mantleLayer1 = planetMantleLayerStates[cellIndex1];
            const PlanetMantleLayerState mantleLayer2 = planetMantleLayerStates[cellIndex2];
            const float bulkDensityKilogramsPerCubicMeter =
                w0 * mantleLayer0.densityViscosityAndTopography.x +
                w1 * mantleLayer1.densityViscosityAndTopography.x +
                w2 * mantleLayer2.densityViscosityAndTopography.x;
            const float felsicDensity = uniforms.diagnosticOverlayScaleLimits.z;
            const float densitySpan = max(uniforms.diagnosticOverlayScaleLimits.w - felsicDensity, 1.0);
            diagnosticScalar = saturate((bulkDensityKilogramsPerCubicMeter - felsicDensity) / densitySpan);
        } else if (overlayModeIndex == 4u) {
            // Crust formation age [years, log-scaled to span young recycling through old cratonic nuclei].
            const PlanetMantleLayerState mantleLayer0 = planetMantleLayerStates[cellIndex0];
            const PlanetMantleLayerState mantleLayer1 = planetMantleLayerStates[cellIndex1];
            const PlanetMantleLayerState mantleLayer2 = planetMantleLayerStates[cellIndex2];
            const float crustAgeSeconds =
                w0 * readCrustAgeSecondsForOverlay(mantleLayer0) +
                w1 * readCrustAgeSecondsForOverlay(mantleLayer1) +
                w2 * readCrustAgeSecondsForOverlay(mantleLayer2);
            const float crustAgeYears = max(0.0, crustAgeSeconds / 31557600.0);
            const float referenceScaleYears = max(uniforms.diagnosticOverlayParameters.w, 1.0);
            diagnosticScalar = saturate(log(1.0 + crustAgeYears) / log(1.0 + referenceScaleYears));
        } else if (overlayModeIndex == 5u) {
            // Interpolate signed heat flux in W/m^2 before the non-linear display mapping.
            diagnosticScalar =
                w0 * s0.interiorThermalState.w +
                w1 * s1.interiorThermalState.w +
                w2 * s2.interiorThermalState.w;
        }
        vertexColorOrDiagnostic = float4(diagnosticScalar, 0.0, 0.0, 0.0);
    }

    // Continuous 6x-amplified topographic slope normal across shared Delaunay vertices so mountain ranges
    // and craters read crisply on both the 3D Globe and the 2:1 Flat Map without detached hexagon seams.
    const float planetRadiusMeters = max(uniforms.surfaceAnchorUpAndRadius.w, 1000.0);
    const float3 e10 = d1 - d0;
    const float3 e20 = d2 - d0;
    const float3 flatTriNormal = normalize(cross(e10, e20));
    const float3 slopedTriNormal = normalize(cross(
        planetRadiusMeters * e10 + (elev1 - elev0) * 6.0 * flatTriNormal,
        planetRadiusMeters * e20 + (elev2 - elev0) * 6.0 * flatTriNormal
    ));
    const float3 smoothNormal = normalize(unitDirection + (slopedTriNormal - flatTriNormal));

    VertexOutput output;
    output.normalDirection = smoothNormal;
    output.temperatureKelvinOrHorizonColumnEnthalpy = temperatureKelvin;
    output.elevationOffsetMeters = elevationOffset;
    output.materialTableIndex = s0.substrateAndMaterial.z;
    output.ambientOcclusionFactor = 1.0;
    output.smoothSurfaceFactor = 1.0;
    output.surfaceLocalPosition = unitDirection;
    output.orbitalOpticsOrHorizonWeightsAndDepth = vertexColorOrDiagnostic;
    output.packedHorizonMaterialIndicesOrSurfaceFaceSlot = 0u;

    if (isFlatMap) {
        const float longitudeRadians =
            (flatMapPositionRadians.x + uniforms.flatMapParams.w) - uniforms.flatMapParams.y;
        const float latitudeRadians = flatMapPositionRadians.y;
        const float horizontalClipCoordinate = (longitudeRadians / kPi) * uniforms.flatMapScale.x;
        const float verticalClipCoordinate =
            ((latitudeRadians - uniforms.flatMapParams.z) / (kPi * 0.5)) * uniforms.flatMapScale.y;
        output.clipPosition = float4(horizontalClipCoordinate, verticalClipCoordinate, 0.5, 1.0);
        output.cellCoordinate = float2(longitudeRadians, latitudeRadians);
    } else {
        const float3 globePosition = computeOrbitalGlobePosition(
            unitDirection, elevationOffset, uniforms.globeParameters.x, uniforms.globeParameters.z
        );
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(globePosition, 1.0));
        output.cellCoordinate = float2(0.5);
    }
    return output;
}
