#include "simulation/PlanetMantleLayerState.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "world/PlanetGlobeGeometry.slang"
#include "world/WorldSurfaceVertex.slang"

float readCrustAgeSecondsForOverlay(PlanetMantleLayerState layer) {
    return float(layer.crustAgeWholeSecondsHigh) * 4294967296.0 +
        (float(layer.crustAgeLowWords.x) + float(layer.crustAgeLowWords.y) * (1.0 / 4294967296.0));
}

struct GlobeVertexUniforms {
    float4x4 viewProjectionMatrix;
    float4 globeParameters;          // x = globeRadius, y = referenceDepthMeters, z = radialReliefScale
    float4 planetRadiusMeters;
    float4 flatMapParams;            // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = stripLonOffsetRad
    float4 flatMapScale;             // xy = map scale, z = orbital subdivision multiplier
    float4 diagnosticOverlayParameters;  // x = overlayModeIndex, y = initialMantleTemperatureKelvin, z = upperMantleReferenceTemperatureKelvin, w = unused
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

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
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
            // Keep the age in years through rasterization so the fragment can apply the logarithmic scale.
            const PlanetMantleLayerState mantleLayer0 = planetMantleLayerStates[cellIndex0];
            const PlanetMantleLayerState mantleLayer1 = planetMantleLayerStates[cellIndex1];
            const PlanetMantleLayerState mantleLayer2 = planetMantleLayerStates[cellIndex2];
            const float crustAgeSeconds =
                w0 * readCrustAgeSecondsForOverlay(mantleLayer0) +
                w1 * readCrustAgeSecondsForOverlay(mantleLayer1) +
                w2 * readCrustAgeSecondsForOverlay(mantleLayer2);
            diagnosticScalar = crustAgeSeconds / 31557600.0;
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
    const float planetRadiusMeters = max(uniforms.planetRadiusMeters.x, 1000.0);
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
    output.globePosition = unitDirection;
    output.opticsOrDiagnostic = vertexColorOrDiagnostic;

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
        output.globePosition = globePosition;
        output.cellCoordinate = float2(0.5);
    }
    return output;
}
