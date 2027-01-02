// Operator 1 (TectonicUpliftAndFaultPass, Mode 0) & Operator 2 (BedrockStratigraphyHardnessPass, Mode 1):
// Evaluates parametric tectonic structural relief (sinuous basin trough, tilted shelf margin, arid deflation basin
// with upwind stratified yardang outcrops, curved fault throw, and block tilt) and dipping layered bedrock erodibility
// / hardness maps at 2048x2048. Strictly <= 250 lines.

#include "meso-evolution/MesoAeolianReliefPrimitives.slang"
#include "meso-evolution/MesoCoastalReliefPrimitives.slang"
#include "meso-evolution/MesoOrogenicReliefPrimitives.slang"
#include "meso-evolution/MesoPlanetaryWorldLockedHelpers.slang"
#include "meso-evolution/MesoStructuralReliefPrimitives.slang"
#include "meso-evolution/MesoTectonicReliefPrimitives.slang"

#ifdef DERIVEAN_DXIL
Sampler2D seedElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D seedSecondaryTexture : register(t1, space0) : register(s1, space0);
Sampler2D operatorWeightsATexture : register(t2, space0) : register(s2, space0);
Sampler2D operatorWeightsBTexture : register(t3, space0) : register(s3, space0);
Sampler2D operatorWeightsCTexture : register(t4, space0) : register(s4, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationSurfaceMaterialTexture : register(u1, space1);
WTexture2D<float4> destinationSeedMasksTexture : register(u2, space1);
ConstantBuffer<MesoTectonicStratigraphyUniforms> tectonicUniforms : register(b0, space2);
#else
ConstantBuffer<MesoTectonicStratigraphyUniforms> tectonicUniforms;
Sampler2D seedElevationTexture;
Sampler2D seedSecondaryTexture;
Sampler2D operatorWeightsATexture;
Sampler2D operatorWeightsBTexture;
Sampler2D operatorWeightsCTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationSurfaceMaterialTexture;
WTexture2D<float4> destinationSeedMasksTexture;
#endif

float evaluateBedrockStratigraphyHardness(float2 domainHorizontalMeters, float elevationMeters,
                                          MesoTectonicStratigraphyUniforms uniforms) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const uint flags = uniforms.passModeDimensionSeedAndFlags.w;
    const float baseHardness = uniforms.stratigraphyHardnessAndThickness.x;
    const float strataContrast = uniforms.stratigraphyHardnessAndThickness.y;
    const float strataThicknessMeters = max(uniforms.stratigraphyHardnessAndThickness.z, 4.0);
    const float dipEastTangent = uniforms.stratigraphyHardnessAndThickness.w;
    const float dipSouthTangent = uniforms.stratigraphyDipLateralAndCaprock.x;
    const float lateralVariationAmplitude = uniforms.stratigraphyDipLateralAndCaprock.y;
    const float caprockThresholdMeters = uniforms.stratigraphyDipLateralAndCaprock.z;
    const float bandWaveNumber = uniforms.stratigraphyDipLateralAndCaprock.w;
    const float basinSofteningWeight = uniforms.basinFloorAndSandSupply.x;
    const bool isPlanetarySeed = (uniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const float elevationBiasMeters = uniforms.worldOriginAndPlanetaryFlags.w;
    const float signedElevationMeters = isPlanetarySeed ? (elevationMeters - elevationBiasMeters) : elevationMeters;

    const float stratigraphicHeightMeters =
        signedElevationMeters - domainHorizontalMeters.x * dipEastTangent - domainHorizontalMeters.y * dipSouthTangent;
    const float strataSignal =
        evaluateSimplexNoiseWithGradient2D(float2(stratigraphicHeightMeters / strataThicknessMeters,
                                                  (domainHorizontalMeters.x + domainHorizontalMeters.y) * 0.00018),
                                           seedSalt ^ 0x51A3u)
            .x;
    const float lateralBand =
        evaluateObliqueStrikeHardnessBand(domainHorizontalMeters, bandWaveNumber, seedSalt) - 0.5;
    const float caprockBoost =
        smoothstep(caprockThresholdMeters - 35.0, caprockThresholdMeters + 45.0, elevationMeters) * 0.22;

    float hardness =
        baseHardness + strataSignal * strataContrast + lateralBand * lateralVariationAmplitude * 1.45 + caprockBoost;

    if ((flags & 2u) != 0u && basinSofteningWeight > 0.01) {
        const float channelWidthMeters = max(uniforms.tectonicTiltAndTrough.y, 400.0);
        const float meanderAmplitudeMeters = uniforms.tectonicTiltAndTrough.z;
        const float axisEastMeters =
            evaluateSinuousTroughAxisEastMeters(domainHorizontalMeters.y, meanderAmplitudeMeters, seedSalt);
        const float troughFloorMask =
            1.0 - smoothstep(channelWidthMeters * 0.42, channelWidthMeters * 0.82,
                             abs(domainHorizontalMeters.x - axisEastMeters));
        hardness = lerp(hardness, 0.14, troughFloorMask * basinSofteningWeight);
    }
    // Preserve high bedrock competence on exposed offshore coastal rock spires so wave abrasion carves basal notches
    // without melting jagged rock pinnacles into smooth blobs.
    if ((flags & 4u) != 0u) {
        const float waterDatumMeters = uniforms.duneWavelengthAndWaterDatum.y;
        const float offshoreSpireMask =
            smoothstep(1450.0, 1850.0, domainHorizontalMeters.y) *
            smoothstep(waterDatumMeters + 4.0, waterDatumMeters + 22.0, elevationMeters);
        hardness = max(hardness, offshoreSpireMask * 0.92);
    }
    // High-competence massive intrusive core when crystalline dome sheeting is active: keeps the towering granite
    // monolith strictly above exfoliation threshold while distant flanking shoulders host subtle frost-scarp benches.
    if (!isPlanetarySeed && uniforms.structuralDomeAndPoljeParameters.y > 0.05) {
        const float2 domeOffset = domainHorizontalMeters - float2(-260.0, -720.0);
        const float domeCoreMask = 1.0 - smoothstep(1380.0, 2040.0, length(domeOffset));
        hardness = lerp(hardness * 0.62, max(hardness, 0.94), domeCoreMask);
    }
    // Competent upland carbonate plateau caprock bench on West/Southwest (aligned exactly with plateau relief
    // boundary!) when soluble-rock dissolution is active; keeps standalone fenglin towers firm yet distinct from plateau.
    if (!isPlanetarySeed && uniforms.structuralDomeAndPoljeParameters.x > 1.0) {
        const float plateauSigned = evaluateWesternCarbonatePlateauSignedMeters(domainHorizontalMeters, seedSalt);
        const float plateauCapMask = smoothstep(-105.0, 125.0, plateauSigned);
        hardness = lerp(clamp(hardness * 0.96, 0.64, 0.77), max(hardness, 0.90), plateauCapMask);
    }
    return clamp(hardness, 0.05, 0.98);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint passMode = tectonicUniforms.passModeDimensionSeedAndFlags.x;
    const uint gridDimension = tectonicUniforms.passModeDimensionSeedAndFlags.y;
    if (threadIdentifier.x >= gridDimension || threadIdentifier.y >= gridDimension) {
        return;
    }
    const int2 texelCoordinate = int2(threadIdentifier.xy);
    const float domainSpanMeters = tectonicUniforms.domainSpanHalfExtentAndWeights.x;
    const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
        threadIdentifier.xy, gridDimension, domainSpanMeters, tectonicUniforms.worldOriginAndPlanetaryFlags.xy);
    const uint flags = tectonicUniforms.passModeDimensionSeedAndFlags.w;
    const bool isPlanetarySeed = (tectonicUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const bool usePerCellWeightMaps =
        isPlanetarySeed && (tectonicUniforms.planetaryImpactAndDipParameters.w > 0.5);
    const float2 operatorWeightsCoordinate =
        computeOperatorWeightsTextureCoordinate(threadIdentifier.xy, gridDimension, domainSpanMeters);
    const float4 operatorWeightsA =
        usePerCellWeightMaps ? operatorWeightsATexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsB =
        usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsC =
        usePerCellWeightMaps ? operatorWeightsCTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);

    if (passMode == 1u) {
        const float elevationMeters = sampleGridTexelNearest(seedElevationTexture, texelCoordinate, gridDimension).x;
        const float4 existingMaterial = sampleGridTexelNearest(seedSecondaryTexture, texelCoordinate, gridDimension);
        const float stratigraphyWeight = tectonicUniforms.domainSpanHalfExtentAndWeights.w;
        float computedHardness =
            evaluateBedrockStratigraphyHardness(domainHorizontalMeters, elevationMeters, tectonicUniforms);
        if (usePerCellWeightMaps) {
            computedHardness = clamp(
                computedHardness + operatorWeightsC.x * 0.14 + operatorWeightsB.x * 0.08 - operatorWeightsC.z * 0.08,
                0.08, 0.96);
        }
        const float blendedHardness = lerp(existingMaterial.x, computedHardness, saturate(stratigraphyWeight));
        destinationSurfaceMaterialTexture.Store(
            threadIdentifier.xy,
            float4(blendedHardness, existingMaterial.y, existingMaterial.z, existingMaterial.w));
        return;
    }

    const float tectonicWeight = tectonicUniforms.domainSpanHalfExtentAndWeights.z;
    const float faultDeltaMeters = evaluateTectonicFaultAndTiltMeters(
        domainHorizontalMeters, tectonicUniforms.tectonicBasinAndFault.y, tectonicUniforms.tectonicBasinAndFault.z,
        tectonicUniforms.tectonicBasinAndFault.w, tectonicUniforms.tectonicTiltAndTrough.x,
        tectonicUniforms.passModeDimensionSeedAndFlags.z);

    if ((flags & 1u) != 0u) {
        const float seedElevationMeters = sampleGridTexelNearest(seedElevationTexture, texelCoordinate, gridDimension).x;
        const float regionalSlopeMeters =
            domainHorizontalMeters.x * tectonicUniforms.tectonicBaseSlopeAndAmplitude.y +
            domainHorizontalMeters.y * tectonicUniforms.tectonicBaseSlopeAndAmplitude.z;
        float structuralReliefMeters = 0.0;
        if (isPlanetarySeed) {
            const float4 seedMasks = sampleGridTexelNearest(seedSecondaryTexture, texelCoordinate, gridDimension);
            const float cellSpacingMeters = domainSpanMeters / max(float(gridDimension - 1u), 1.0);
            const float eastElevation =
                sampleGridTexelNearest(seedElevationTexture, texelCoordinate + int2(2, 0), gridDimension).x;
            const float westElevation =
                sampleGridTexelNearest(seedElevationTexture, texelCoordinate + int2(-2, 0), gridDimension).x;
            const float southElevation =
                sampleGridTexelNearest(seedElevationTexture, texelCoordinate + int2(0, 2), gridDimension).x;
            const float northElevation =
                sampleGridTexelNearest(seedElevationTexture, texelCoordinate + int2(0, -2), gridDimension).x;
            const float localSeedSlope =
                length(float2(eastElevation - westElevation, southElevation - northElevation)) /
                max(4.0 * cellSpacingMeters, 1.0);
            structuralReliefMeters = evaluatePlanetarySeedStructuralReliefMeters(
                domainHorizontalMeters, seedElevationMeters, localSeedSlope, seedMasks, operatorWeightsA,
                operatorWeightsB, operatorWeightsC, tectonicUniforms);
            destinationSurfaceMaterialTexture.Store(
                threadIdentifier.xy,
                evaluatePlanetarySeedInitialMaterial(domainHorizontalMeters, seedElevationMeters, seedMasks,
                                                     operatorWeightsA, operatorWeightsB, operatorWeightsC,
                                                     tectonicUniforms));
        } else {
            destinationSurfaceMaterialTexture.Store(threadIdentifier.xy, float4(0.5, 0.0, 0.0, 0.0));
        }
        destinationElevationTexture.Store(
            threadIdentifier.xy,
            max(seedElevationMeters + (faultDeltaMeters + regionalSlopeMeters + structuralReliefMeters) * tectonicWeight,
                8.0));
        return;
    }

    float elevationMeters = tectonicUniforms.tectonicBaseSlopeAndAmplitude.x;
    float initialSandMeters = 0.0;
    float initialAlluvialMeters = 0.0;
    float structuralSharpness = 0.0;

    if ((flags & 2u) != 0u) {
        evaluateSinuousBasinTroughSurface(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                          initialAlluvialMeters, structuralSharpness);
    } else if ((flags & 4u) != 0u) {
        evaluateTiltedCoastalMarginSurface(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                           initialAlluvialMeters, initialSandMeters, structuralSharpness);
    } else if ((flags & 8u) != 0u) {
        evaluateAridDeflationBasinAndSandSheet(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                               initialSandMeters, structuralSharpness);
    } else if ((flags & 16u) != 0u) {
        evaluateFaultRivenCrestMassifSurface(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                             initialAlluvialMeters, structuralSharpness);
    } else if ((flags & 32u) != 0u) {
        evaluateRollingFoothillGradientSurface(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                               initialAlluvialMeters, structuralSharpness);
    } else if (tectonicUniforms.tectonicBaseSlopeAndAmplitude.w > 1.0 ||
               tectonicUniforms.structuralDomeAndPoljeParameters.x > 1.0 ||
               tectonicUniforms.structuralDomeAndPoljeParameters.y > 0.05) {
        evaluateGeneralStructuralUpliftSurface(domainHorizontalMeters, tectonicUniforms, elevationMeters,
                                               initialAlluvialMeters, structuralSharpness);
    } else {
        elevationMeters += domainHorizontalMeters.x * tectonicUniforms.tectonicBaseSlopeAndAmplitude.y +
                           domainHorizontalMeters.y * tectonicUniforms.tectonicBaseSlopeAndAmplitude.z;
    }

    // Apply tectonic fault throw strictly to dry uplifted bedrock (never lifting a flat marine floor above water datum
    // or breaking smooth active channel hydraulic grade!).
    const float waterDatumMeters = tectonicUniforms.duneWavelengthAndWaterDatum.y;
    const float dryLandFaultGate =
        (waterDatumMeters > 1.0) ? smoothstep(waterDatumMeters + 10.0, waterDatumMeters + 46.0, elevationMeters) : 1.0;
    const float faultModulation = (((flags & 2u) != 0u) ? saturate(structuralSharpness * 1.15) : 1.0) * dryLandFaultGate;
    const float finalElevationMeters = max(elevationMeters + faultDeltaMeters * tectonicWeight * faultModulation, 16.0);
    destinationElevationTexture.Store(threadIdentifier.xy, finalElevationMeters);
    destinationSurfaceMaterialTexture.Store(
        threadIdentifier.xy, float4(0.5, initialSandMeters, initialAlluvialMeters, 0.0));
    destinationSeedMasksTexture.Store(
        threadIdentifier.xy, float4(structuralSharpness, structuralSharpness, 0.0, 0.25));
}
