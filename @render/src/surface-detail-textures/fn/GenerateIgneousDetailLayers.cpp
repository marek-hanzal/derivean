#include "surface-detail-textures/fn/GenerateIgneousDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {

SurfaceDetailHeightField generateGraniteGneissDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(10.5f, 15.0f, 9.5f);

    const PeriodicGradientLattice2d warpLatticeX = buildPeriodicGradientLattice2d(8, 8, 1013U);
    const PeriodicGradientLattice2d warpLatticeY = buildPeriodicGradientLattice2d(8, 8, 2027U);
    const PeriodicGradientLattice2d roughLow = buildPeriodicGradientLattice2d(16, 16, 3041U);
    const PeriodicGradientLattice2d roughMiddle = buildPeriodicGradientLattice2d(32, 32, 4057U);
    const PeriodicGradientLattice2d roughHigh = buildPeriodicGradientLattice2d(64, 64, 5077U);
    const PeriodicGradientLattice2d mineralSpeckleFine = buildPeriodicGradientLattice2d(96, 96, 6089U);
    const PeriodicGradientLattice2d mineralSpeckleMicro = buildPeriodicGradientLattice2d(128, 128, 7103U);

    const PeriodicVoronoiLattice2d primaryFractures = buildPeriodicVoronoiLattice2d(5, 5, 0.88f, 8117U);
    const PeriodicVoronoiLattice2d cleavageFacets = buildPeriodicVoronoiLattice2d(11, 11, 0.90f, 9133U);
    const PeriodicVoronoiLattice2d crystalInterlock = buildPeriodicVoronoiLattice2d(27, 27, 0.92f, 10151U);

    constexpr float twoPi = 2.0f * std::numbers::pi_v<float>;

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpOffsetX = samplePeriodicGradientNoise2d(warpLatticeX, normalizedX, normalizedY) * 0.032f;
        const float warpOffsetY = samplePeriodicGradientNoise2d(warpLatticeY, normalizedX, normalizedY) * 0.032f;
        const float warpedX = normalizedX + warpOffsetX;
        const float warpedY = normalizedY + warpOffsetY;

        const PeriodicDetailVoronoiSample fracture =
            samplePeriodicVoronoi2d(primaryFractures, warpedX + 0.17f, warpedY + 0.43f);
        const PeriodicDetailVoronoiSample facet = samplePeriodicVoronoi2d(
            cleavageFacets, normalizedX + warpOffsetX * 0.65f + 0.53f, normalizedY + warpOffsetY * 0.65f + 0.29f);
        const PeriodicDetailVoronoiSample crystal =
            samplePeriodicVoronoi2d(crystalInterlock, normalizedX + 0.71f, normalizedY + 0.13f);

        const float planarCleavage =
            facet.facetElevation * 0.42f +
            (facet.offsetFromFeatureX * facet.facetTiltX + facet.offsetFromFeatureY * facet.facetTiltY) * 0.24f;
        const float crystalCleavage =
            crystal.facetElevation * 0.20f +
            (crystal.offsetFromFeatureX * crystal.facetTiltX + crystal.offsetFromFeatureY * crystal.facetTiltY) * 0.12f;
        const float gneissFoliation =
            std::sin(twoPi * (normalizedY * 6.0f + normalizedX * 2.0f + warpOffsetX * 9.0f)) * 0.055f;
        const float ridgedMicroGrain =
            samplePeriodicRidgedNoise2d(normalizedX, normalizedY, roughLow, roughMiddle, roughHigh);

        const float primaryCrackCut = 1.0f - smoothstepRange(0.012f, 0.078f, fracture.edgeDistance);
        const float secondaryCrackCut = 1.0f - smoothstepRange(0.008f, 0.052f, facet.edgeDistance);
        const float hairlineCrystalCut = 1.0f - smoothstepRange(0.005f, 0.035f, crystal.edgeDistance);

        const float heightSample = 0.56f + planarCleavage * 0.52f + crystalCleavage * 0.36f + gneissFoliation +
                                   ridgedMicroGrain * 0.14f - primaryCrackCut * 0.54f - secondaryCrackCut * 0.26f -
                                   hairlineCrystalCut * 0.09f;

        // Quartz (bright), feldspar (mid), and biotite mica (dark flecks) mineral salt-and-pepper grain.
        const float fineSpeckle = samplePeriodicGradientNoise2d(mineralSpeckleFine, normalizedX, normalizedY);
        const float microSpeckle = samplePeriodicGradientNoise2d(mineralSpeckleMicro, normalizedX, normalizedY);
        const float biotiteSpot = smoothstepRange(0.36f, 0.72f, -fineSpeckle * 0.65f - microSpeckle * 0.35f);
        const float quartzFlecks = smoothstepRange(0.30f, 0.72f, fineSpeckle * 0.60f + microSpeckle * 0.40f);
        const float mineralAlbedo = 0.50f + (facet.mineralTone - 0.5f) * 0.16f + (crystal.mineralTone - 0.5f) * 0.14f +
                                    quartzFlecks * 0.24f - biotiteSpot * 0.26f - primaryCrackCut * 0.24f -
                                    secondaryCrackCut * 0.10f;

        const float crystalGlintSmoothness = (crystal.variantScalar > 0.68f ? -0.10f : 0.0f) - quartzFlecks * 0.06f;
        const float roughnessSample = 0.50f + crystalGlintSmoothness + biotiteSpot * 0.10f +
                                      (1.0f - ridgedMicroGrain) * 0.08f + primaryCrackCut * 0.20f +
                                      secondaryCrackCut * 0.10f;

        const float fractureLip = smoothstepRange(0.035f, 0.085f, fracture.edgeDistance) *
                                  (1.0f - smoothstepRange(0.085f, 0.16f, fracture.edgeDistance));
        const float facetLip = smoothstepRange(0.025f, 0.065f, facet.edgeDistance) *
                               (1.0f - smoothstepRange(0.065f, 0.12f, facet.edgeDistance));

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(mineralAlbedo, 0.08f, 0.92f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.12f, 0.90f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(fractureLip * 0.70f + facetLip * 0.35f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - primaryCrackCut * 0.68f - secondaryCrackCut * 0.34f, 0.24f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateColumnarBasaltDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(11.5f, 17.5f, 10.5f);

    const PeriodicGradientLattice2d jointWarpX = buildPeriodicGradientLattice2d(10, 10, 12101U);
    const PeriodicGradientLattice2d jointWarpY = buildPeriodicGradientLattice2d(10, 10, 13109U);
    const PeriodicGradientLattice2d conchoidalLow = buildPeriodicGradientLattice2d(12, 12, 14107U);
    const PeriodicGradientLattice2d conchoidalMiddle = buildPeriodicGradientLattice2d(24, 24, 15121U);
    const PeriodicGradientLattice2d conchoidalHigh = buildPeriodicGradientLattice2d(48, 48, 16127U);
    const PeriodicGradientLattice2d basaltGrain = buildPeriodicGradientLattice2d(96, 96, 17137U);

    // Low-jitter Voronoi yields crisp 5- and 6-sided columnar cooling polygons.
    const PeriodicVoronoiLattice2d coolingColumns = buildPeriodicVoronoiLattice2d(7, 7, 0.54f, 18143U);
    const PeriodicVoronoiLattice2d splinterFractures = buildPeriodicVoronoiLattice2d(15, 15, 0.80f, 19157U);
    const PeriodicVoronoiLattice2d vesiclePits = buildPeriodicVoronoiLattice2d(43, 43, 0.84f, 20161U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicGradientNoise2d(jointWarpX, normalizedX, normalizedY) * 0.015f;
        const float warpY = samplePeriodicGradientNoise2d(jointWarpY, normalizedX, normalizedY) * 0.015f;

        const PeriodicDetailVoronoiSample column =
            samplePeriodicVoronoi2d(coolingColumns, normalizedX + warpX + 0.29f, normalizedY + warpY + 0.41f);
        const PeriodicDetailVoronoiSample splinter = samplePeriodicVoronoi2d(
            splinterFractures, normalizedX + warpX * 1.4f + 0.61f, normalizedY + warpY * 1.4f + 0.17f);
        const PeriodicDetailVoronoiSample vesicle =
            samplePeriodicVoronoi2d(vesiclePits, normalizedX + 0.37f, normalizedY + 0.73f);

        const float coolingJointCut = 1.0f - smoothstepRange(0.018f, 0.088f, column.edgeDistance);
        const float splinterCrackCut = 1.0f - smoothstepRange(0.008f, 0.048f, splinter.edgeDistance);

        // Sharp conchoidal curved hackle facets across each polygonal column face.
        const float conchoidalRidges = samplePeriodicRidgedNoise2d(normalizedX + column.facetTiltX * 0.04f,
                                                                   normalizedY + column.facetTiltY * 0.04f,
                                                                   conchoidalLow, conchoidalMiddle, conchoidalHigh);
        const float columnTilt =
            (column.offsetFromFeatureX * column.facetTiltX + column.offsetFromFeatureY * column.facetTiltY) * 0.20f;
        const float splinterStep =
            (splinter.facetElevation - 0.5f) * 0.14f +
            (splinter.offsetFromFeatureX * splinter.facetTiltX + splinter.offsetFromFeatureY * splinter.facetTiltY) *
                0.12f;

        // Sparse concave volcanic gas vesicles.
        const float vesicleGate = smoothstepRange(0.64f, 0.78f, vesicle.variantScalar);
        const float vesiclePit = vesicleGate * (1.0f - smoothstepRange(0.08f, 0.25f, vesicle.nearestDistance));
        const float fineTexture = samplePeriodicGradientNoise2d(basaltGrain, normalizedX, normalizedY);

        const float heightSample = 0.72f + (column.facetElevation - 0.5f) * 0.24f + columnTilt + splinterStep +
                                   conchoidalRidges * 0.16f + fineTexture * 0.025f - coolingJointCut * 0.74f -
                                   splinterCrackCut * 0.24f - vesiclePit * 0.24f;

        const float polygonRimWear = smoothstepRange(0.055f, 0.105f, column.edgeDistance) *
                                     (1.0f - smoothstepRange(0.105f, 0.19f, column.edgeDistance));
        const float splinterRimWear = smoothstepRange(0.028f, 0.062f, splinter.edgeDistance) *
                                      (1.0f - smoothstepRange(0.062f, 0.115f, splinter.edgeDistance));

        const float albedoSample = 0.52f + (column.mineralTone - 0.5f) * 0.14f + conchoidalRidges * 0.09f +
                                   polygonRimWear * 0.12f + fineTexture * 0.04f - coolingJointCut * 0.30f -
                                   splinterCrackCut * 0.12f - vesiclePit * 0.18f;
        const float roughnessSample = 0.44f - conchoidalRidges * 0.08f + polygonRimWear * 0.12f +
                                      coolingJointCut * 0.24f + vesiclePit * 0.22f + fineTexture * 0.05f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.08f, 0.90f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.12f, 0.90f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(polygonRimWear * 0.85f + splinterRimWear * 0.40f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] =
            std::clamp(1.0f - coolingJointCut * 0.76f - splinterCrackCut * 0.32f - vesiclePit * 0.42f, 0.18f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
