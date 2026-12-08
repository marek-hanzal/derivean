// Crust differentiation and Airy compensation share one conserved mass, composition and energy budget across intermediate phase changes. (471 lines)
#pragma once

#include "simulation/CrustAge.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/CrustComposition.slang"
#include "simulation/interior/CrustMassQuantization.slang"
#include "simulation/interior/MantleMeltSupply.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

void advanceCrustalDifferentiationAndIsostasyGpu(
    float4 reservoirParams,
    float4 crustParams,
    float4 convectionParams,
    float4 twoLayerParams,
    float4 rbPhysicsParams,
    float4 diffDensityParams,
    float initialMantleSourceMassLow,
    float4 diffRateParams,
    float4 isostasyParams,
    float4 isostasyBoundsParams,
    float crustSolidusTempKelvin,
    float previousConductiveLidMeters,
    float updatedConductiveLidMeters,
    float surfaceTempKelvin,
    float surfaceSolidFraction,
    bool isRheologicallyLocked,
    float initialMantleTemperatureLowKelvin,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow,
    float replenishedUpperMantleFraction,
    float deltaSeconds,
    uint3 crustAgeDurationWords,
    inout float3 crustAndLithosphereState,
    inout uint3 crustAgeWords,
    inout float4 densityViscosityAndTopography,
    inout float4 massConservationState,
    inout float4 meltDepletionAndReplenishmentState,
    inout float2 replenishedMeltDepletionState,
    inout float bedrockElevationMeters,
    inout uint updatedMaterialIndex
) {
    const uint interiorFlags = uint(convectionParams.w + 0.5);
    const bool enableGeothermal = ((interiorFlags & 1u) != 0u);
    const bool enableDiffIsostasy = ((interiorFlags & 16u) != 0u);
    const bool isSilicate = (isostasyBoundsParams.z >= 0.0);

    const float upperMantleTemp = max(reservoirParams.x + (upperMantleDeltaHigh + upperMantleDeltaLow), reservoirParams.y);
    const float upperRefTemp = twoLayerParams.y;
    const float maxChemCrust = max(diffRateParams.z, 100.0);
    const float safeLid = max(updatedConductiveLidMeters, 0.0);
    const float initialMantleSourceMassHigh = diffDensityParams.y;
    const float initialMantleFelsicMass = 0.10 * initialMantleSourceMassHigh;
    const float felsicPartitionD = 1.0 / 9.0; // Shaw (1970) bulk solid/melt partition coefficient D for incompatible felsic component

    // Shared mass/volume/composition authority (identical on CPU and GPU, #95): never destructively
    // clamp stored thickness on input; derive thickness strictly from authoritative crust mass & density.
    const float safeInputThickness = max(crustAndLithosphereState.x, 0.0);
    float felsicFrac = clamp(crustAndLithosphereState.y, 0.0, 1.0);
    const float initialRhoCrust = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
    float crustMass = (massConservationState.x > 0.0 || safeInputThickness <= 0.0)
        ? max(massConservationState.x, 0.0)
        : (safeInputThickness * initialRhoCrust);
    float chemCrust = crustMass / initialRhoCrust;
    float mantleSourceMassDelta = massConservationState.y;
    float cumulativeDelaminated = massConservationState.z;
    float mantleFelsicMassDelta = massConservationState.w;
    float upperMantleDepletedMeltMassHigh = meltDepletionAndReplenishmentState.x;
    float upperMantleDepletedMeltMassLow = meltDepletionAndReplenishmentState.y;
    if (upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow < 0.0) {
        upperMantleDepletedMeltMassHigh = crustMass;
        upperMantleDepletedMeltMassLow = 0.0;
    }
    float upperMantleReplenishedFertileFractionHigh = meltDepletionAndReplenishmentState.z;
    float upperMantleReplenishedFertileFractionLow = meltDepletionAndReplenishmentState.w;
    float upperMantleReplenishedDepletedMeltMassHigh = replenishedMeltDepletionState.x;
    float upperMantleReplenishedDepletedMeltMassLow = replenishedMeltDepletionState.y;
    if (upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow <= 0.0) {
        upperMantleReplenishedDepletedMeltMassHigh = 0.0;
        upperMantleReplenishedDepletedMeltMassLow = 0.0;
    }
    const float initialReplenishedFertileFraction =
        upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow;
    if (initialReplenishedFertileFraction <= 0.0) {
        upperMantleReplenishedFertileFractionHigh = 0.0;
        upperMantleReplenishedFertileFractionLow = 0.0;
        upperMantleReplenishedDepletedMeltMassHigh = 0.0;
        upperMantleReplenishedDepletedMeltMassLow = 0.0;
    } else if (initialReplenishedFertileFraction >= 1.0) {
        upperMantleReplenishedFertileFractionHigh = 1.0;
        upperMantleReplenishedFertileFractionLow = 0.0;
        upperMantleDepletedMeltMassHigh = 0.0;
        upperMantleDepletedMeltMassLow = 0.0;
    }

    const float asthLog10Vis = computeAsthenosphereLog10ViscosityGpu(
        diffDensityParams, twoLayerParams, rbPhysicsParams, upperMantleTemp
    );

    if (!enableGeothermal || !enableDiffIsostasy || !isSilicate) {
        const float lithThickness = computeMechanicalLithosphereThicknessGpu(
            crustParams, isostasyBoundsParams, safeLid, chemCrust, surfaceTempKelvin, upperMantleTemp
        );
        crustAndLithosphereState = float3(chemCrust, felsicFrac, lithThickness);
        densityViscosityAndTopography = float4(initialRhoCrust, asthLog10Vis, 0.0, densityViscosityAndTopography.w);
        massConservationState = float4(crustMass, mantleSourceMassDelta, cumulativeDelaminated, mantleFelsicMassDelta);
        meltDepletionAndReplenishmentState = float4(
            upperMantleDepletedMeltMassHigh,
            upperMantleDepletedMeltMassLow,
            upperMantleReplenishedFertileFractionHigh,
            upperMantleReplenishedFertileFractionLow
        );
        replenishedMeltDepletionState = float2(
            upperMantleReplenishedDepletedMeltMassHigh, upperMantleReplenishedDepletedMeltMassLow
        );
        return;
    }

    if (deltaSeconds > 0.0) {
        // Persist Rayleigh-Benard lower-mantle convective replenishment in authoritative two-pool upper-mantle
        // state before remelting/extraction so both retained fertile rock fraction and each pool's cumulative
        // depletion survive across subsequent steps and warming (#95):
        //   D_resident' = D_resident * (1 - f_upwell)
        //   D_replenished' = D_replenished * (1 - f_upwell)
        //   phi_replenished' = phi_replenished * (1 - f_upwell) + f_upwell
        const float clampedReplenishedFraction = clamp(replenishedUpperMantleFraction, 0.0, 1.0);
        if (clampedReplenishedFraction > 0.0) {
            scaleDownNonNegativeDoubleSingleGpu(
                upperMantleDepletedMeltMassHigh,
                upperMantleDepletedMeltMassLow,
                clampedReplenishedFraction
            );
            scaleDownNonNegativeDoubleSingleGpu(
                upperMantleReplenishedDepletedMeltMassHigh,
                upperMantleReplenishedDepletedMeltMassLow,
                clampedReplenishedFraction
            );

            const float remainingNonFertileFraction = max(
                0.0,
                (1.0 - upperMantleReplenishedFertileFractionHigh) - upperMantleReplenishedFertileFractionLow
            );
            const float fertileFractionIncrement = clampedReplenishedFraction * remainingNonFertileFraction;
            if (fertileFractionIncrement > 0.0) {
                addDoubleSingleFastMathSafe(
                    upperMantleReplenishedFertileFractionHigh,
                    upperMantleReplenishedFertileFractionLow,
                    fertileFractionIncrement
                );
                if (upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow >= 1.0) {
                    upperMantleReplenishedFertileFractionHigh = 1.0;
                    upperMantleReplenishedFertileFractionLow = 0.0;
                }
            }
        }

        const float rhoMantleEndmember = max(diffDensityParams.x, 1000.0);
        const float rhoFelsicEndmember = max(diffDensityParams.z, 1000.0);
        const float lidGrowth = max(0.0, safeLid - max(previousConductiveLidMeters, 0.0));
        const float primaryExtractMeters = isRheologicallyLocked ? (clamp(diffRateParams.x, 0.0, 1.0) * lidGrowth) : 0.0;

        float volcanicExtractMeters = 0.0;
        const float plumeExcess = max(0.0, upperMantleTemp - upperRefTemp);
        if (plumeExcess > 0.0 && diffRateParams.y > 0.0) {
            const float normThick = min(chemCrust / maxChemCrust, 1.0);
            const float capTrans = max(0.0, 1.0 - normThick * normThick);
            const float rawRate = diffRateParams.y * (plumeExcess / 100.0) * capTrans;
            volcanicExtractMeters = min(rawRate * deltaSeconds, max(0.0, maxChemCrust - chemCrust - primaryExtractMeters));
        }

        const bool activeRemelt = (!isRheologicallyLocked && surfaceTempKelvin > crustSolidusTempKelvin && crustMass > 0.0);
        if (activeRemelt && volcanicExtractMeters <= 0.0) {
            const float remeltDecay = computeOneMinusExpMinusXGpu(deltaSeconds / 1.57788e9); // 50 yr
            const float requestedReturnMass = (0.5 * remeltDecay) * crustMass;
            const float newCrustMass = max(0.0, crustMass - requestedReturnMass);
            const float returnedMass = max(0.0, crustMass - newCrustMass);
            const float returnedFelsicMass = returnedMass * felsicFrac;
            crustMass = newCrustMass;
            mantleSourceMassDelta += returnedMass;
            mantleFelsicMassDelta += returnedFelsicMass;
            if (returnedMass > 0.0) {
                const float currentResidentDepletedMass =
                    max(0.0, upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow);
                const float currentReplenishedDepletedMass =
                    max(0.0, upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow);
                const float totalDepletedMass = currentResidentDepletedMass + currentReplenishedDepletedMass;
                if (totalDepletedMass > 0.0) {
                    float residentReturnMass = 0.0;
                    float replenishedReturnMass = 0.0;
                    if (currentResidentDepletedMass <= 0.0) {
                        replenishedReturnMass = returnedMass;
                    } else if (currentReplenishedDepletedMass <= 0.0) {
                        residentReturnMass = returnedMass;
                    } else {
                        replenishedReturnMass = returnedMass * (currentReplenishedDepletedMass / totalDepletedMass);
                        residentReturnMass = returnedMass - replenishedReturnMass;
                    }
                    if (residentReturnMass > 0.0) {
                        addDoubleSingleFastMathSafe(
                            upperMantleDepletedMeltMassHigh,
                            upperMantleDepletedMeltMassLow,
                            -residentReturnMass
                        );
                        if (upperMantleDepletedMeltMassHigh + upperMantleDepletedMeltMassLow <= 0.0) {
                            upperMantleDepletedMeltMassHigh = 0.0;
                            upperMantleDepletedMeltMassLow = 0.0;
                        }
                    }
                    if (replenishedReturnMass > 0.0) {
                        addDoubleSingleFastMathSafe(
                            upperMantleReplenishedDepletedMeltMassHigh,
                            upperMantleReplenishedDepletedMeltMassLow,
                            -replenishedReturnMass
                        );
                        if (upperMantleReplenishedDepletedMeltMassHigh + upperMantleReplenishedDepletedMeltMassLow <= 0.0) {
                            upperMantleReplenishedDepletedMeltMassHigh = 0.0;
                            upperMantleReplenishedDepletedMeltMassLow = 0.0;
                        }
                    }
                }
            }
            chemCrust = crustMass / initialRhoCrust;
        }

        // Age belongs to rigid crust even when the mantle supplies no new material.
        crustAgeWords = isRheologicallyLocked
            ? addCrustAgeDurationGpu(crustAgeWords, crustAgeDurationWords)
            : uint3(0u);

        const float totalExtractMeters = max(0.0, primaryExtractMeters + volcanicExtractMeters);
        const float excessAboveSolidusKelvin = computeMantleExcessAboveSolidusKelvinGpu(
            reservoirParams.x,
            initialMantleTemperatureLowKelvin,
            reservoirParams.y,
            upperMantleDeltaHigh,
            upperMantleDeltaLow
        );
        const float batchMeltFraction =
            (totalExtractMeters > 0.0) ? computeMantleBatchMeltFractionFromExcessGpu(excessAboveSolidusKelvin) : 0.0;
        if (totalExtractMeters > 0.0 && batchMeltFraction > 0.0) {
            float availableMantleMassHigh = initialMantleSourceMassHigh;
            float availableMantleMassLow = initialMantleSourceMassLow;
            addDoubleSingleFastMathSafe(availableMantleMassHigh, availableMantleMassLow, mantleSourceMassDelta);
            const float availableMantleMass = max(0.0, availableMantleMassHigh + availableMantleMassLow);
            float columnMassHigh = availableMantleMassHigh;
            float columnMassLow = availableMantleMassLow;
            addDoubleSingleFastMathSafe(columnMassHigh, columnMassLow, crustMass);
            const float2 totalColumnSilicateMass = float2(columnMassHigh, columnMassLow);
            // Physical Katz et al. (2003, §2.1) equilibrium melt-supply upper bound over the persisted
            // two-pool upper-mantle source state (resident depleted fraction 1 - phi_replenished with
            // cumulative depletion D_resident, plus replenished lower-mantle fraction phi_replenished with
            // its own cumulative depletion D_replenished):
            //   M_avail = min(
            //       max(0, F * (1 - phi_replenished) * M_col - D_resident) +
            //       max(0, F * phi_replenished * M_col - D_replenished),
            //       M_source
            //   ).
            const float currentReplenishedFertileFraction = clamp(
                upperMantleReplenishedFertileFractionHigh + upperMantleReplenishedFertileFractionLow,
                0.0,
                1.0
            );
            const float residentColumnFraction = max(
                0.0,
                (1.0 - upperMantleReplenishedFertileFractionHigh) - upperMantleReplenishedFertileFractionLow
            );
            const float residentEquilibriumMeltMass = computeRemainingMantleMeltMassGpu(
                totalColumnSilicateMass,
                batchMeltFraction * residentColumnFraction,
                float2(upperMantleDepletedMeltMassHigh, upperMantleDepletedMeltMassLow)
            );
            const float replenishedEquilibriumMeltMass = computeRemainingMantleMeltMassGpu(
                totalColumnSilicateMass,
                batchMeltFraction * currentReplenishedFertileFraction,
                float2(upperMantleReplenishedDepletedMeltMassHigh, upperMantleReplenishedDepletedMeltMassLow)
            );
            const float combinedEquilibriumMeltMass =
                residentEquilibriumMeltMass + replenishedEquilibriumMeltMass;
            const float availableMeltMass = min(combinedEquilibriumMeltMass, availableMantleMass);
            const float availableMantleFelsicMass = clamp(
                initialMantleFelsicMass + mantleFelsicMassDelta,
                0.0,
                availableMantleMass
            );
            const float availableMantleUltramaficMass = max(0.0, availableMantleMass - availableMantleFelsicMass);
            const float mantleFelsicFrac =
                (availableMantleMass > 1.0e-6) ? (availableMantleFelsicMass / availableMantleMass) : 0.0;
            // Shaw (1970) Eq. (11) equilibrium batch melting: C_liquid = C_source / (F + D * (1 - F)),
            // where F = F(3.5 GPa, T_u) is the Katz et al. (2003) two-branch dry peridotite batch melt
            // fraction (F = 0 at/below solidus 1761.525 K; F = 1 at/above liquidus 2186.15 K, yielding
            // C_liquid = C_source identically at complete melting), independent of C_source and step size.
            const float extractFelsicTarget = (mantleFelsicFrac > 0.0)
                ? clamp(
                      mantleFelsicFrac / (batchMeltFraction + felsicPartitionD * (1.0 - batchMeltFraction)),
                      0.0,
                      1.0
                  )
                : 0.0;
            const float rhoExtractTarget = computeCrustBulkDensityGpu(diffDensityParams, extractFelsicTarget);
            const float remainingCapMeters = max(0.0, maxChemCrust - chemCrust);
            const float cappedExtractMeters = min(totalExtractMeters, remainingCapMeters);
            float extractedMass = min(cappedExtractMeters * rhoExtractTarget, availableMeltMass);
            if (extractedMass > 0.0) {
                const float minFelsicMass = max(0.0, extractedMass - availableMantleUltramaficMass);
                const float maxFelsicMass = min(extractedMass, availableMantleFelsicMass);
                float extractedFelsicMass = clamp(
                    extractedMass * extractFelsicTarget,
                    minFelsicMass,
                    maxFelsicMass
                );
                const float addedThicknessMeters =
                    extractedFelsicMass / rhoFelsicEndmember + (extractedMass - extractedFelsicMass) / rhoMantleEndmember;
                if (addedThicknessMeters > remainingCapMeters && addedThicknessMeters > 1.0e-6) {
                    const float volScale = remainingCapMeters / addedThicknessMeters;
                    extractedMass *= volScale;
                    extractedFelsicMass *= volScale;
                }
                if (extractedMass > 0.0) {
                    const float oldCrustMass = crustMass;
                    float newCrustMass = oldCrustMass;
                    float actualAddedMass = 0.0;
                    computeQuantizedCrustMassAdditionGpu(
                        oldCrustMass,
                        extractedMass,
                        newCrustMass,
                        actualAddedMass
                    );
                    if (actualAddedMass > 0.0) {
                        const float scaledFelsicMass = extractedFelsicMass * (actualAddedMass / extractedMass);
                        const float actualMinFelsic = max(0.0, actualAddedMass - availableMantleUltramaficMass);
                        const float actualMaxFelsic = min(actualAddedMass, availableMantleFelsicMass);
                        const float targetAddedFelsic = clamp(scaledFelsicMass, actualMinFelsic, actualMaxFelsic);
                        const float newFelsicFrac = clamp(
                            felsicFrac + (targetAddedFelsic - actualAddedMass * felsicFrac) / newCrustMass,
                            0.0,
                            1.0
                        );
                        // Exact cancellation-free FP32 crust felsic delta matching (newCrustMass, newFelsicFrac).
                        const float recordedFelsicDelta = clamp(
                            actualAddedMass * felsicFrac + newCrustMass * (newFelsicFrac - felsicFrac),
                            actualMinFelsic,
                            actualMaxFelsic
                        );
                        if (isRheologicallyLocked) {
                            const float survivingCrustFraction = oldCrustMass / newCrustMass;
                            crustAgeWords = retainCrustAgeFractionGpu(crustAgeWords, survivingCrustFraction);
                        }
                        crustMass = newCrustMass;
                        felsicFrac = newFelsicFrac;
                        mantleSourceMassDelta -= actualAddedMass;
                        mantleFelsicMassDelta -= recordedFelsicDelta;
                        // Record exact cumulative melt depletion per pool from the single stored FP32 crust
                        // mass increment while keeping each pool strictly within its equilibrium supply (#95):
                        //   D_resident'' = D_resident' + residentAddedMass
                        //   D_replenished'' = D_replenished' + replenishedAddedMass
                        //   residentAddedMass + replenishedAddedMass == actualAddedMass
                        float residentAddedMass = 0.0;
                        float replenishedAddedMass = 0.0;
                        if (residentEquilibriumMeltMass <= 0.0) {
                            replenishedAddedMass = actualAddedMass;
                        } else if (replenishedEquilibriumMeltMass <= 0.0) {
                            residentAddedMass = actualAddedMass;
                        } else if (combinedEquilibriumMeltMass > 0.0) {
                            const float replenishedShare =
                                replenishedEquilibriumMeltMass / combinedEquilibriumMeltMass;
                            const float minimumReplenishedAddedMass =
                                max(0.0, actualAddedMass - residentEquilibriumMeltMass);
                            const float maximumReplenishedAddedMass =
                                min(actualAddedMass, replenishedEquilibriumMeltMass);
                            replenishedAddedMass = clamp(
                                actualAddedMass * replenishedShare,
                                minimumReplenishedAddedMass,
                                maximumReplenishedAddedMass
                            );
                            residentAddedMass = max(0.0, actualAddedMass - replenishedAddedMass);
                        } else {
                            residentAddedMass = actualAddedMass;
                        }
                        if (residentAddedMass > 0.0) {
                            addDoubleSingleFastMathSafe(
                                upperMantleDepletedMeltMassHigh,
                                upperMantleDepletedMeltMassLow,
                                residentAddedMass
                            );
                        }
                        if (replenishedAddedMass > 0.0) {
                            addDoubleSingleFastMathSafe(
                                upperMantleReplenishedDepletedMeltMassHigh,
                                upperMantleReplenishedDepletedMeltMassLow,
                                replenishedAddedMass
                            );
                        }
                    }
                }
            }
        }

        const float preReworkRho = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
        chemCrust = crustMass / preReworkRho;

        if (chemCrust >= diffRateParams.w && upperMantleTemp > isostasyParams.x && isostasyParams.y > 0.0 && felsicFrac > 1.0e-6) {
            const float thermalDrive = clamp((upperMantleTemp - isostasyParams.x) / 150.0, 0.0, 3.0);
            const float thicknessDrive = clamp((chemCrust - diffRateParams.w) / 6000.0, 0.15, 2.0);
            const float reworkFactor = computeOneMinusExpMinusXGpu(
                (deltaSeconds / isostasyParams.y) * thermalDrive * thicknessDrive
            );
            if (felsicFrac < 0.85) {
                const float updatedFelsic = felsicFrac + reworkFactor * (0.85 - felsicFrac);
                const float conservedFelsicMass = crustMass * felsicFrac;
                const float reworkedCrustMass = conservedFelsicMass / updatedFelsic;
                const float delaminatedMass = max(0.0, crustMass - reworkedCrustMass);
                if (delaminatedMass > 0.0 && reworkedCrustMass > 0.0) {
                    const float quantizedFelsic = clamp(conservedFelsicMass / reworkedCrustMass, felsicFrac, 0.85);
                    const float felsicResidual =
                        reworkedCrustMass * (quantizedFelsic - felsicFrac) - delaminatedMass * felsicFrac;
                    crustMass = reworkedCrustMass;
                    mantleSourceMassDelta += delaminatedMass;
                    cumulativeDelaminated += delaminatedMass;
                    mantleFelsicMassDelta -= felsicResidual;
                    felsicFrac = quantizedFelsic;
                }
            }
        }
    }

    const float rhoCrust = computeCrustBulkDensityGpu(diffDensityParams, felsicFrac);
    chemCrust = crustMass / rhoCrust;
    const float lithThickness = computeMechanicalLithosphereThicknessGpu(
        crustParams, isostasyBoundsParams, safeLid, chemCrust, surfaceTempKelvin, upperMantleTemp
    );
    const float rhoMantle = max(diffDensityParams.x, 1000.0);
    const float alphaM = max(isostasyParams.w, 0.0);

    const float airyChemElev = chemCrust * ((rhoMantle - rhoCrust) / rhoMantle);
    const float dynamicSwell = alphaM * max(isostasyParams.z, 0.0) * (upperMantleTemp - upperRefTemp);
    const float thermalSubsidence = alphaM * lithThickness * 0.5 * max(0.0, upperRefTemp - surfaceTempKelvin);
    const float previousAppliedIsostaticElevationMeters = densityViscosityAndTopography.w;
    const float equilibriumIsostaticElevationMeters = airyChemElev + dynamicSwell - thermalSubsidence;
    const float maximumReliefMeters = max(isostasyBoundsParams.y, 100.0);
    const float previousBedrockElevationMeters = bedrockElevationMeters;
    bedrockElevationMeters = clamp(
        previousBedrockElevationMeters +
            (equilibriumIsostaticElevationMeters - previousAppliedIsostaticElevationMeters),
        -maximumReliefMeters,
        maximumReliefMeters
    );
    // Keep bedrock minus the applied offset invariant when isostasy meets either relief bound.
    const float appliedIsostaticElevationMeters = previousAppliedIsostaticElevationMeters +
        (bedrockElevationMeters - previousBedrockElevationMeters);

    if (isRheologicallyLocked) {
        if (chemCrust >= 2000.0 && felsicFrac >= 0.70 && isostasyBoundsParams.w >= 0.0) {
            updatedMaterialIndex = uint(isostasyBoundsParams.w + 0.5);
        } else if (chemCrust >= 400.0 && felsicFrac >= 0.30 && isostasyBoundsParams.z >= 0.0) {
            updatedMaterialIndex = uint(isostasyBoundsParams.z + 0.5);
        }
    }

    crustAndLithosphereState = float3(chemCrust, felsicFrac, lithThickness);
    densityViscosityAndTopography = float4(rhoCrust, asthLog10Vis, dynamicSwell, appliedIsostaticElevationMeters);
    massConservationState = float4(crustMass, mantleSourceMassDelta, cumulativeDelaminated, mantleFelsicMassDelta);
    meltDepletionAndReplenishmentState = float4(
        upperMantleDepletedMeltMassHigh,
        upperMantleDepletedMeltMassLow,
        upperMantleReplenishedFertileFractionHigh,
        upperMantleReplenishedFertileFractionLow
    );
    replenishedMeltDepletionState = float2(
        upperMantleReplenishedDepletedMeltMassHigh, upperMantleReplenishedDepletedMeltMassLow
    );
}
