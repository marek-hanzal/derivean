// Cohesive watertight dual-Delaunay planetary vertex shader supporting:
// 1. Adaptive N=48 / N=4 / N=2 / N=1 1:1 surface-to-space horizon sphere (#107, #108),
// 2. Smooth subdivided watertight 3D Orbital Globe preview with continuous topographic slope normals, smooth material albedo & GPU-only diagnostic overlays (#97),
// 3. A three-strip equirectangular flat map. All views use the same vertex format and cell attributes (400 lines).
#include "simulation/PlanetMantleLayerState.slang"
#include "simulation/SurfaceColumnElevation.slang"
#include "simulation/PhaseEquilibriumCommon.slang"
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
    float4 flatMapScale;             // x = scaleX, y = scaleY, z = orbitalSubdivMultiplier, w = unused
    float4 diagnosticOverlayParameters;  // x = overlayModeIndex, y = initialMantleTemperatureKelvin, z = upperMantleReferenceTemperatureKelvin, w = crustAgeScaleYears
    float4 diagnosticOverlayScaleLimits; // x = maxChemicalCrustMeters, y = maxLithosphereMeters, z = felsicDensity, w = mantleDensity
};

struct PlanetGlobeVertex {
    float4 directionAndFlatMapLongitude;
    float flatMapLatitudeRadians;
    uint sourceTriangleFirstVertex;
    uint sourceTriangleCorner;
    uint cellIndex;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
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

// Exact closed-form integer barycentric subdivision for arbitrary N >= 1 (N * N CCW sub-triangles per Delaunay triangle).
// Shared triangle edges evaluate identical integer ratios (iu/N, iv/N, iw/N) on both incident triangles (zero cracks, #107, #108).
void decodeBarycentricSubdivisionVertex(
    uint subVertexIndex,
    uint subdivN,
    out uint iuOut,
    out uint ivOut
) {
    if (subdivN <= 1u) {
        iuOut = (subVertexIndex == 1u) ? 1u : 0u;
        ivOut = (subVertexIndex == 2u) ? 1u : 0u;
        return;
    }
    const uint subTriIdx = subVertexIndex / 3u;
    const uint corner = subVertexIndex - subTriIdx * 3u;
    const uint totalSubTris = subdivN * subdivN;
    const uint rev = (totalSubTris - 1u) - min(subTriIdx, totalSubTris - 1u);
    uint k = uint(floor(sqrt(float(rev) + 0.25)));
    if ((k + 1u) * (k + 1u) <= rev) {
        k += 1u;
    }
    if (k * k > rev) {
        k -= 1u;
    }
    const uint row = (subdivN - 1u) - k;
    const uint rowStart = row * (2u * subdivN - row);
    const uint offsetInRow = subTriIdx - rowStart;
    const uint col = offsetInRow >> 1u;
    const bool isInverted = (offsetInRow & 1u) != 0u;
    if (!isInverted) {
        // Upward CCW sub-triangle: (col, row), (col + 1, row), (col, row + 1)
        iuOut = col + ((corner == 1u) ? 1u : 0u);
        ivOut = row + ((corner == 2u) ? 1u : 0u);
    } else {
        // Inverted CCW sub-triangle: (col + 1, row), (col + 1, row + 1), (col, row + 1)
        iuOut = col + ((corner == 2u) ? 0u : 1u);
        ivOut = row + ((corner == 0u) ? 0u : 1u);
    }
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
        const float h0 = max(s0.depthAndMomentum.x, 1.0e-3);
        const float h1 = max(s1.depthAndMomentum.x, 1.0e-3);
        const float h2 = max(s2.depthAndMomentum.x, 1.0e-3);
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
        float interpDepth = 0.0;
        float interpDepthEnthalpy = 0.0;
        if (iw > 0u) {
            elevationOffset += w0 * elev0;
            interpDepth += w0 * h0;
            interpDepthEnthalpy += w0 * (s0.thermalAndRates.x + s0.doubleSingleLow.x);
        }
        if (iu > 0u) {
            elevationOffset += w1 * elev1;
            interpDepth += w1 * h1;
            interpDepthEnthalpy += w1 * (s1.thermalAndRates.x + s1.doubleSingleLow.x);
        }
        if (iv > 0u) {
            elevationOffset += w2 * elev2;
            interpDepth += w2 * h2;
            interpDepthEnthalpy += w2 * (s2.thermalAndRates.x + s2.doubleSingleLow.x);
        }
        const float specificEnthalpy = interpDepthEnthalpy / max(interpDepth, 1.0e-3);

        const float3 anchorEast = uniforms.surfaceAnchorEastAndMode.xyz;
        const float3 anchorUp = uniforms.surfaceAnchorUpAndRadius.xyz;
        const float3 anchorNorth = uniforms.surfaceAnchorNorthAndBias.xyz;
        const float planetRadiusMeters = uniforms.surfaceAnchorUpAndRadius.w;
        const float totalElevationMeters = elevationOffset + uniforms.surfaceAnchorNorthAndBias.w;

        // Exact cancellation-free transform from 1:1 ECEF sphere to local ENU (+X=East, +Y=Up, +Z=-North).
        const float pEast = dot(unitDirection, anchorEast);
        const float pNorth = dot(unitDirection, anchorNorth);
        const float pUp = dot(unitDirection, anchorUp);
        const float radialDropFactor =
            (pUp >= 0.0) ? (-(pEast * pEast + pNorth * pNorth) / (1.0 + pUp)) : (pUp - 1.0);
        const float fullRadiusMeters = planetRadiusMeters + totalElevationMeters;
        const float3 localPosition = float3(
            fullRadiusMeters * pEast,
            planetRadiusMeters * radialDropFactor + totalElevationMeters * pUp,
            -fullRadiusMeters * pNorth
        );

        // Zero-facet topographic slope normal perturbation from real Delaunay vertex relief (#108):
        const float3 e10 = d1 - d0;
        const float3 e20 = d2 - d0;
        const float3 flatTriNormal = normalize(cross(e10, e20));
        const float3 slopedTriNormal = normalize(cross(
            planetRadiusMeters * e10 + (elev1 - elev0) * flatTriNormal,
            planetRadiusMeters * e20 + (elev2 - elev0) * flatTriNormal
        ));
        const float3 smoothSlopedEcef = normalize(unitDirection + (slopedTriNormal - flatTriNormal));
        const float3 localNormal = normalize(float3(
            dot(smoothSlopedEcef, anchorEast),
            dot(smoothSlopedEcef, anchorUp),
            -dot(smoothSlopedEcef, anchorNorth)
        ));

        VertexOutput output;
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(localPosition, 1.0));
        output.normalDirection = localNormal;
        output.temperatureKelvin = specificEnthalpy;
        output.elevationOffsetMeters = elevationOffset;
        output.materialTableIndex = uniforms.globeParameters.w;
        output.ambientOcclusionFactor = 1.0;
        output.cellCoordinate = float2(localPosition.x, -localPosition.z);
        output.smoothSurfaceFactor = 1.0;
        output.surfaceLocalPosition = localPosition;
        // Interpolate coefficients of the actual radial position. Their common scale
        // cancels when comparing weights, matching the CPU's ray-plane barycentrics.
        const float homogeneousScale = fullRadiusMeters * inverseDirectionLength;
        output.orbitalColorAndEmissivityOrHorizonWeights = float4(float3(w0, w1, w2) * homogeneousScale, 0.0);
        output.packedHorizonMaterialIndices = packHorizonMaterialIndices(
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
    const float elev0 = s0.substrateAndMaterial.x + max(s0.depthAndMomentum.x, 1.0e-3) - refDepth;
    const float elev1 = s1.substrateAndMaterial.x + max(s1.depthAndMomentum.x, 1.0e-3) - refDepth;
    const float elev2 = s2.substrateAndMaterial.x + max(s2.depthAndMomentum.x, 1.0e-3) - refDepth;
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
            // Basal geothermal / heat-pipe flux [W/m^2, log10 across 0.01 .. 1e5 W/m^2] (reads planetCellStates only).
            const float basalGeothermalFlux =
                w0 * s0.interiorThermalState.w +
                w1 * s1.interiorThermalState.w +
                w2 * s2.interiorThermalState.w;
            const float logTenFlux = log(max(basalGeothermalFlux, 1.0e-3)) * 0.4342944819;
            diagnosticScalar = saturate((logTenFlux + 2.0) / 7.0);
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
    output.temperatureKelvin = temperatureKelvin;
    output.elevationOffsetMeters = elevationOffset;
    output.materialTableIndex = s0.substrateAndMaterial.z;
    output.ambientOcclusionFactor = 1.0;
    output.smoothSurfaceFactor = 1.0;
    output.surfaceLocalPosition = unitDirection;
    output.orbitalColorAndEmissivityOrHorizonWeights = vertexColorOrDiagnostic;
    output.packedHorizonMaterialIndices = 0u;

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
        const float scaledRelief = clamp(elevationOffset * uniforms.globeParameters.z, -0.22, 0.30);
        const float renderRadius = uniforms.globeParameters.x + scaledRelief;
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(unitDirection * renderRadius, 1.0));
        output.cellCoordinate = float2(renderRadius, 0.0); // Orbital globe has no chart coordinates.
    }
    return output;
}
