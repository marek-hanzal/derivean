#pragma once

// Continuous radial CDLOD geomorphing (Strugar 2009; docs/credits.md) — position, elevation, fine-to-coarse 2s-stencil
// normal interpolation, and vertex attributes — plus fail-safe perimeter downward skirts for Pass 1 heightfield chunks.

float3 evaluateHeightfieldCoarseNormal(int2 evenCorner, float centerElevation, HeightfieldStageLayout layout,
                                       out float macroCurvatureOut) {
    const int lastGridIndex = layout.verticesPerSide - 1;
    const float leftElevation = evenCorner.x >= 2
        ? evaluateHeightfieldElevation(int2(evenCorner.x - 2, evenCorner.y), layout)
        : (2.0 * evaluateHeightfieldElevation(int2(evenCorner.x - 1, evenCorner.y), layout) - centerElevation);
    const float rightElevation = evenCorner.x <= lastGridIndex - 2
        ? evaluateHeightfieldElevation(int2(evenCorner.x + 2, evenCorner.y), layout)
        : (2.0 * evaluateHeightfieldElevation(int2(evenCorner.x + 1, evenCorner.y), layout) - centerElevation);
    const float northElevation = evenCorner.y >= 2
        ? evaluateHeightfieldElevation(int2(evenCorner.x, evenCorner.y - 2), layout)
        : (2.0 * evaluateHeightfieldElevation(int2(evenCorner.x, evenCorner.y - 1), layout) - centerElevation);
    const float southElevation = evenCorner.y <= lastGridIndex - 2
        ? evaluateHeightfieldElevation(int2(evenCorner.x, evenCorner.y + 2), layout)
        : (2.0 * evaluateHeightfieldElevation(int2(evenCorner.x, evenCorner.y + 1), layout) - centerElevation);
    macroCurvatureOut = clamp(((leftElevation + rightElevation + northElevation + southElevation) * 0.25 -
                               centerElevation) / max(2.0 * layout.spacing, 0.25), -1.0, 1.0);
    const float inverseCoarseSpacing = 0.5 / layout.spacing;
    const float slopeEast =
        evaluateEdgePreservingAxisSlope(leftElevation, centerElevation, rightElevation, inverseCoarseSpacing);
    const float slopeSouth =
        evaluateEdgePreservingAxisSlope(northElevation, centerElevation, southElevation, inverseCoarseSpacing);
    return computeSlopeNormalOnChart(layout.chunkOrigin + float2(evenCorner) * layout.spacing, slopeEast, slopeSouth,
                                     layout.radius);
}

HeightfieldCornerSample sampleHeightfieldCornerWithMorph(int2 corner, HeightfieldStageLayout layout,
                                                         float normalMorphWeight) {
    HeightfieldCornerSample sample = sampleHeightfieldCornerAttributes(corner, layout);
    if (normalMorphWeight >= 0.9999) {
        sample.radialNormal = evaluateHeightfieldCoarseNormal(corner, sample.elevation, layout, sample.macroCurvature);
        return sample;
    }
    sample.radialNormal = evaluateHeightfieldCornerNormal(corner, sample.elevation, layout, sample.macroCurvature);
    if (normalMorphWeight > 1.0e-4) {
        float coarseMacroCurvature = 0.0;
        const float3 coarseNormal =
            evaluateHeightfieldCoarseNormal(corner, sample.elevation, layout, coarseMacroCurvature);
        sample.radialNormal = normalize(lerp(sample.radialNormal, coarseNormal, normalMorphWeight));
        sample.macroCurvature = lerp(sample.macroCurvature, coarseMacroCurvature, normalMorphWeight);
    }
    return sample;
}

PlanetSurfaceVertexOutput buildStitchedHeightfieldVertexOutput(int2 firstCorner, int2 secondCorner, float2 chart,
    HeightfieldStageLayout layout, float normalMorphWeight) {
    const HeightfieldCornerSample firstSample = sampleHeightfieldCornerWithMorph(firstCorner, layout, normalMorphWeight);
    const HeightfieldCornerSample secondSample =
        sampleHeightfieldCornerWithMorph(secondCorner, layout, normalMorphWeight);
    const float4 stitchedLayerCoverAndCurvature = float4(
        0.5 * (firstSample.surfaceLayerCover.xyz + secondSample.surfaceLayerCover.xyz),
        0.5 * (firstSample.macroCurvature + secondSample.macroCurvature));
    return buildHeightfieldVertexOutput(
        0.5 * (projectSurfaceClip(firstSample.point) + projectSurfaceClip(secondSample.point)),
        normalize(firstSample.radialNormal + secondSample.radialNormal),
        0.5 * (firstSample.point + secondSample.point), chart,
        0.5 * (firstSample.elevation + secondSample.elevation),
        0.5 * (firstSample.matteAlbedo + secondSample.matteAlbedo),
        0.5 * (firstSample.temperatureKelvin + secondSample.temperatureKelvin), layout.radius,
        0.5 * (firstSample.liquidWaterFraction + secondSample.liquidWaterFraction),
        0.5 * (firstSample.surfaceOpticalChannels + secondSample.surfaceOpticalChannels),
        0.5 * (firstSample.mineralGrainScale + secondSample.mineralGrainScale), layout.geologicalStructure,
        stitchedLayerCoverAndCurvature, layout.chunkLayerRegimesAndIce,
        0.5 * (firstSample.magmaCrustWeight + secondSample.magmaCrustWeight),
        0.5 * (firstSample.magmaBulkTemperatureKelvin + secondSample.magmaBulkTemperatureKelvin),
        0.5 * (firstSample.surfaceLayerCover.w + secondSample.surfaceLayerCover.w));
}

PlanetSurfaceVertexOutput buildMorphedHeightfieldOddVertexOutput(int2 gridCorner, int2 firstCorner, int2 secondCorner,
    float2 chart, HeightfieldStageLayout layout, float morphFactor) {
    if (morphFactor >= 0.9999) {
        return buildStitchedHeightfieldVertexOutput(firstCorner, secondCorner, chart, layout, 1.0);
    }
    const HeightfieldCornerSample fineSample = sampleHeightfieldCorner(gridCorner, layout);
    const HeightfieldCornerSample firstSample = sampleHeightfieldCornerWithMorph(firstCorner, layout, 1.0);
    const HeightfieldCornerSample secondSample = sampleHeightfieldCornerWithMorph(secondCorner, layout, 1.0);
    const float4 coarseClip = 0.5 * (projectSurfaceClip(firstSample.point) + projectSurfaceClip(secondSample.point));
    const float3 coarseNormal = normalize(firstSample.radialNormal + secondSample.radialNormal);
    const float3 coarsePoint = 0.5 * (firstSample.point + secondSample.point);
    const float4 morphedLayerCoverAndCurvature = float4(
        lerp(fineSample.surfaceLayerCover.xyz,
             0.5 * (firstSample.surfaceLayerCover.xyz + secondSample.surfaceLayerCover.xyz), morphFactor),
        lerp(fineSample.macroCurvature, 0.5 * (firstSample.macroCurvature + secondSample.macroCurvature), morphFactor));
    return buildHeightfieldVertexOutput(
        lerp(projectSurfaceClip(fineSample.point), coarseClip, morphFactor),
        normalize(lerp(fineSample.radialNormal, coarseNormal, morphFactor)),
        lerp(fineSample.point, coarsePoint, morphFactor), chart,
        lerp(fineSample.elevation, 0.5 * (firstSample.elevation + secondSample.elevation), morphFactor),
        lerp(fineSample.matteAlbedo, 0.5 * (firstSample.matteAlbedo + secondSample.matteAlbedo), morphFactor),
        lerp(fineSample.temperatureKelvin, 0.5 * (firstSample.temperatureKelvin + secondSample.temperatureKelvin),
             morphFactor),
        layout.radius,
        lerp(fineSample.liquidWaterFraction, 0.5 * (firstSample.liquidWaterFraction + secondSample.liquidWaterFraction),
             morphFactor),
        lerp(fineSample.surfaceOpticalChannels,
             0.5 * (firstSample.surfaceOpticalChannels + secondSample.surfaceOpticalChannels), morphFactor),
        lerp(fineSample.mineralGrainScale, 0.5 * (firstSample.mineralGrainScale + secondSample.mineralGrainScale),
             morphFactor),
        layout.geologicalStructure, morphedLayerCoverAndCurvature, layout.chunkLayerRegimesAndIce,
        lerp(fineSample.magmaCrustWeight, 0.5 * (firstSample.magmaCrustWeight + secondSample.magmaCrustWeight),
             morphFactor),
        lerp(fineSample.magmaBulkTemperatureKelvin,
             0.5 * (firstSample.magmaBulkTemperatureKelvin + secondSample.magmaBulkTemperatureKelvin), morphFactor),
        lerp(fineSample.surfaceLayerCover.w,
             0.5 * (firstSample.surfaceLayerCover.w + secondSample.surfaceLayerCover.w), morphFactor));
}

PlanetSurfaceVertexOutput evaluateMorphedHeightfieldGridVertex(int2 gridCorner, uint coarseEdges,
    int cellsPerChunkSide, HeightfieldStageLayout layout) {
    const float2 chart = layout.chunkOrigin + float2(gridCorner) * layout.spacing;
    const bool stitchSouth = (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));
    if (stitchSouth || stitchEast) {
        const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
        return buildStitchedHeightfieldVertexOutput(gridCorner - delta, gridCorner + delta, chart, layout, 1.0);
    }
    const uint finerEdges = coarseEdges >> 4u;
    const bool onFinerEdgeBorder =
        (gridCorner.x == 0 && (finerEdges & 1u) != 0u) ||
        (gridCorner.x == cellsPerChunkSide && (finerEdges & 2u) != 0u) ||
        (gridCorner.y == 0 && (finerEdges & 4u) != 0u) ||
        (gridCorner.y == cellsPerChunkSide && (finerEdges & 8u) != 0u);
    const bool morphEnabled = uniforms.enableHeightfieldGeomorphing > 0.5;
    const float2 observerChartMeters =
        float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
    const float morphFactor = onFinerEdgeBorder
        ? 0.0
        : evaluateSurfaceChunkMorphFactor(
              chart, layout.chunkEdgeMeters, observerChartMeters, uniforms.chartUpWorldAndReserved.w, morphEnabled);
    int2 firstCorner;
    int2 secondCorner;
    if (morphFactor > 1.0e-4 && resolveOddGridMorphCorners(gridCorner, firstCorner, secondCorner)) {
        return buildMorphedHeightfieldOddVertexOutput(gridCorner, firstCorner, secondCorner, chart, layout,
                                                      morphFactor);
    }
    const HeightfieldCornerSample cornerSample = sampleHeightfieldCornerWithMorph(gridCorner, layout, morphFactor);
    return buildHeightfieldVertexOutput(projectSurfaceClip(cornerSample.point), cornerSample.radialNormal,
        cornerSample.point, chart, cornerSample.elevation, cornerSample.matteAlbedo, cornerSample.temperatureKelvin,
        layout.radius, cornerSample.liquidWaterFraction, cornerSample.surfaceOpticalChannels,
        cornerSample.mineralGrainScale, layout.geologicalStructure,
        float4(cornerSample.surfaceLayerCover.xyz, cornerSample.macroCurvature), layout.chunkLayerRegimesAndIce,
        cornerSample.magmaCrustWeight, cornerSample.magmaBulkTemperatureKelvin, cornerSample.surfaceLayerCover.w);
}

bool isFinerWaterClosingSkirtEdge(float chunkEdgeMeters, uint coarseEdges, uint skirtSide,
                                  float liquidWaterFraction) {
    const uint finerEdges = coarseEdges >> 4u;
    return chunkEdgeMeters <= 64.5 && ((finerEdges & (1u << skirtSide)) != 0u) && liquidWaterFraction > 0.05;
}

void applyHeightfieldSkirtVertex(inout PlanetSurfaceVertexOutput output, float2 chart, float chunkEdgeMeters,
                                 float radius, uint coarseEdges, uint skirtSide, bool isSkirtBottom) {
    const bool isUnderwaterClosingSkirt =
        isFinerWaterClosingSkirtEdge(chunkEdgeMeters, coarseEdges, skirtSide, output.liquidWaterAndGrainScale.x);
    if (isUnderwaterClosingSkirt) {
        if (uniforms.isShadowDepthPass > 0.5) {
            // Underwater closing skirts seal Pass-2 refraction edges only and must never cast shadows onto the seabed.
            output.liquidWaterAndGrainScale.x = 1.0;
            return;
        }
        // Seal the 64 m Pass-1 <-> 32 m Pass-2 shallow coastal underwater window with a pure diffuse turquoise-albedo
        // skirt: zero liquidWater eliminates Fresnel sky reflection, while wetness = 1.0 and snow = 0.0 keep the
        // shadow origin at the 0 m water surface and let PlanetSurface.frag damp air-interface sheen below 0.35 m.
        output.liquidWaterAndGrainScale.x = 0.0;
        output.surfaceOpticalChannels.y = 1.0;
        output.surfaceOpticalChannels.w = 0.0;
        output.surfaceLayerCoverAndCurvature.xyz = float3(0.0, 0.0, 0.0);
        output.surfaceThermalAndMeltCrust.z = 0.0;
    }
    if (!isSkirtBottom) {
        return;
    }
    float skirtDepthMeters = 0.0;
    if (isUnderwaterClosingSkirt) {
        // Seal the full -64 m Pass-1 seabed clamp (+8 m quantization/wave margin) so grazing views at 32 m <-> 64 m
        // never expose an open void window behind Pass-2 translucent water.
        skirtDepthMeters = 72.0;
    } else {
        // Only drop downward skirts on solid terrain: Pass-1 opaque water vertices on non-finer edges must never hang
        // sky-reflecting vertical curtains below waterline where adjacent Pass-2 refraction rays could sample them.
        const float solidSkirtMask = 1.0 - smoothstep(0.05, 0.20, output.liquidWaterAndGrainScale.x);
        skirtDepthMeters = clamp(0.10 * chunkEdgeMeters, 0.06, 160.0) * solidSkirtMask;
    }
    if (skirtDepthMeters <= 1.0e-4) {
        return;
    }
    const float3 outwardUnit = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 displacedPoint =
        output.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz - outwardUnit * skirtDepthMeters;
    output.clipPosition = projectSurfaceClip(displacedPoint);
    output.surfaceOffsetFromEyeMeters = displacedPoint - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = displacedPoint / radius + float3(0.0, 1.0, 0.0);
    if (isUnderwaterClosingSkirt) {
        output.materialCoordinatesMeters.y -= skirtDepthMeters;
    }
}
