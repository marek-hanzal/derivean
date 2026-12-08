// Nested-grid ray traversal and continuous height intersection form one first-hit query. The entry
// and exit of each grid cell also bound its height patches and determine hit ownership (419 lines).
struct SurfaceProbeRayHit {
    float distanceMeters;
    float rawElevationOffsetMeters;
    uint domainIndex;
    SurfaceCellState cellState;
};

static const uint kSurfaceProbeWorkgroupSize = 64u;
static const float kTargetProbeCellsPerWorker = 8.0;
groupshared float sharedProbeStartingSide;
groupshared float sharedProbeHitDistances[kSurfaceProbeWorkgroupSize];
groupshared uint sharedFirstProbeHitWorker;
groupshared SurfaceProbeRayHit sharedFirstProbeHit;

float2 intersectProbeSlab(float origin, float direction, float minimum, float maximum, float limit, bool includeBoundary) {
    if (direction == 0.0) {
        const bool inside = includeBoundary ? (origin >= minimum && origin <= maximum) : (origin > minimum && origin < maximum);
        return inside ? float2(0.0, limit) : float2(limit, 0.0);
    }
    const float firstDistance = (minimum - origin) / direction;
    const float secondDistance = (maximum - origin) / direction;
    return float2(min(firstDistance, secondDistance), max(firstDistance, secondDistance));
}

float probeBoundaryDistance(float origin, float direction, float coordinate, float limit) {
    return direction == 0.0 ? limit : (coordinate - origin) / direction;
}

float probePatchClearance(float3 point, float4 cornerHeightsMeters, float2 fraction, float planetRadiusMeters) {
    return point.z + computeCurvatureDropMeters(point.x, point.y, planetRadiusMeters) -
        interpolateSurfaceProbePatch(cornerHeightsMeters, fraction);
}

bool intersectProbeHeightPatch(
    float3 startPoint,
    float3 endPoint,
    float2 startFraction,
    float2 endFraction,
    float4 cornerHeightsMeters,
    float planetRadiusMeters,
    float startingSide,
    out float hitFraction
) {
    hitFraction = 0.0;
    if (startingSide * probePatchClearance(startPoint, cornerHeightsMeters, startFraction, planetRadiusMeters) <= 0.0) {
        return true;
    }

    // Within a dual quad, bilinear height is quadratic along the ray. Use the local quadratic
    // curvature term to locate a possible interior crossing, then test the full curved height (#120).
    // Reversing the clearance for an underside ray makes a local maximum the crossing candidate.
    const float3 pointChange = endPoint - startPoint;
    const float2 fractionChange = endFraction - startFraction;
    const float southEastRise = cornerHeightsMeters.y - cornerHeightsMeters.x;
    const float westNorthRise = cornerHeightsMeters.z - cornerHeightsMeters.x;
    const float mixedRise = (cornerHeightsMeters.w - cornerHeightsMeters.z) - southEastRise;
    const float2 startGradient = float2(southEastRise, westNorthRise) + mixedRise * startFraction.yx;
    const float clearanceSlope = startingSide * (
        pointChange.z + dot(startPoint.xy, pointChange.xy) / planetRadiusMeters - dot(startGradient, fractionChange)
    );
    const float clearanceQuadratic = startingSide * (
        dot(pointChange.xy, pointChange.xy) / (2.0 * planetRadiusMeters) - mixedRise * fractionChange.x * fractionChange.y
    );

    float upperFraction = 1.0;
    if (clearanceQuadratic > 0.0) {
        const float minimumFraction = -clearanceSlope / (2.0 * clearanceQuadratic);
        if (minimumFraction > 0.0 && minimumFraction < 1.0 && startingSide * probePatchClearance(
                startPoint + minimumFraction * pointChange,
                cornerHeightsMeters,
                startFraction + minimumFraction * fractionChange,
                planetRadiusMeters
            ) <= 0.0) {
            upperFraction = minimumFraction;
        }
    }
    if (upperFraction == 1.0 &&
        startingSide * probePatchClearance(endPoint, cornerHeightsMeters, endFraction, planetRadiusMeters) > 0.0) {
        return false;
    }

    float lowerFraction = 0.0;
    for (uint iteration = 0u; iteration < 16u; ++iteration) {
        const float midpoint = 0.5 * (lowerFraction + upperFraction);
        if (startingSide * probePatchClearance(
                startPoint + midpoint * pointChange,
                cornerHeightsMeters,
                startFraction + midpoint * fractionChange,
                planetRadiusMeters
            ) <= 0.0) {
            upperFraction = midpoint;
        } else {
            lowerFraction = midpoint;
        }
    }
    hitFraction = upperFraction;
    return true;
}

bool traceProbeCell(
    float3 rayOrigin,
    float3 rayDirection,
    uint domainIndex,
    int2 cell,
    float2 gridMinimum,
    float2 cellDistances,
    float startingSide,
    out SurfaceProbeRayHit hit
) {
    hit = (SurfaceProbeRayHit)0;
    SurfaceCellState cellState;
    const float2 cellDynamics = evaluateCellRawSurfaceDynamics(domainIndex, cell.x, cell.y, cellState);
    const float cellElevationMeters = cellDynamics.x;
    const float3 startPoint = rayOrigin + rayDirection * cellDistances.x;
    const float3 endPoint = rayOrigin + rayDirection * cellDistances.y;
    const float radiusMeters = max(uniforms.rayOriginMeters.w, 1.0);
    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    if (probeUsesDetailedLiquidTop(domainIndex, cellState)) {
        const float2 cellMinimumMeters = gridMinimum + float2(cell) * spacingMeters;
        const float2 startFraction = saturate((startPoint.xy - cellMinimumMeters) / spacingMeters);
        const float2 endFraction = saturate((endPoint.xy - cellMinimumMeters) / spacingMeters);
        const float4 cornerHeightsMeters = readDetailedLiquidTopHeights(cell, cellElevationMeters);
        float hitFraction;
        if (!intersectDetailedLiquidTop(
                startPoint, endPoint, startFraction, endFraction, cornerHeightsMeters, startingSide, hitFraction
            )) {
            return false;
        }
        hit.distanceMeters = lerp(cellDistances.x, cellDistances.y, hitFraction);
        const float2 positionMeters = rayOrigin.xy + rayDirection.xy * hit.distanceMeters;
        const float2 cellFraction = lerp(startFraction, endFraction, hitFraction);
        hit.rawElevationOffsetMeters = detailedLiquidTopHeightMeters(cornerHeightsMeters, cellFraction) +
            computeCurvatureDropMeters(positionMeters.x, positionMeters.y, radiusMeters);
        hit.domainIndex = domainIndex;
        hit.cellState = cellState;
        return true;
    }

    const float heightHeadroomMeters = domainIndex > 0u ? computeSurfaceCliffThresholdMeters(spacingMeters) : 0.0;
    // A smooth patch containing this cell differs from its height by at most the cliff threshold.
    if (startingSide > 0.0) {
        const float2 horizontalChange = endPoint.xy - startPoint.xy;
        const float horizontalLengthSquared = dot(horizontalChange, horizontalChange);
        const float nearestFraction = horizontalLengthSquared > 0.0
            ? saturate(-dot(startPoint.xy, horizontalChange) / horizontalLengthSquared)
            : 0.0;
        const float2 nearestPoint = startPoint.xy + nearestFraction * horizontalChange;
        const float minimumCurvatureDrop = computeCurvatureDropMeters(nearestPoint.x, nearestPoint.y, radiusMeters);
        if (min(startPoint.z, endPoint.z) + minimumCurvatureDrop > cellElevationMeters + heightHeadroomMeters) {
            return false;
        }
    } else {
        const float maximumCurvatureDrop = max(
            computeCurvatureDropMeters(startPoint.x, startPoint.y, radiusMeters),
            computeCurvatureDropMeters(endPoint.x, endPoint.y, radiusMeters)
        );
        if (max(startPoint.z, endPoint.z) + maximumCurvatureDrop < cellElevationMeters - heightHeadroomMeters) {
            return false;
        }
    }

    // A cell intersects up to three dual quads along a ray. Clip each piece at its centerlines
    // so discontinuous cliff faces are tested on the correct side.
    const float2 center = gridMinimum + (float2(cell) + 0.5) * spacingMeters;
    const float eastCenterDistance = domainIndex > 0u
        ? probeBoundaryDistance(rayOrigin.x, rayDirection.x, center.x, cellDistances.y)
        : cellDistances.y;
    const float northCenterDistance = domainIndex > 0u
        ? probeBoundaryDistance(rayOrigin.y, rayDirection.y, center.y, cellDistances.y)
        : cellDistances.y;
    const float intervalEnds[3] = {
        min(eastCenterDistance, northCenterDistance), max(eastCenterDistance, northCenterDistance), cellDistances.y
    };
    float startDistance = cellDistances.x;
    for (uint patchIndex = 0u; patchIndex < 3u && startDistance < cellDistances.y; ++patchIndex) {
        const float endDistance = min(intervalEnds[patchIndex], cellDistances.y);
        if (endDistance <= startDistance) {
            continue;
        }
        const float3 intervalStart = rayOrigin + rayDirection * startDistance;
        const float3 intervalEnd = rayOrigin + rayDirection * endDistance;
        const float2 startCoordinate = computeSurfaceCellCoordinate(domainIndex, intervalStart.xy);
        const float2 endCoordinate = computeSurfaceCellCoordinate(domainIndex, intervalEnd.xy);
        const SurfaceHeightPatch patch = readSurfaceHeightPatch(
            domainIndex, 0.5 * (startCoordinate + endCoordinate), cellDynamics
        );
        const float2 startFraction = computeSurfaceHeightPatchFraction(patch, startCoordinate);
        const float2 endFraction = computeSurfaceHeightPatchFraction(patch, endCoordinate);
        float hitFraction;
        if (intersectProbeHeightPatch(
                intervalStart, intervalEnd, startFraction, endFraction, patch.cornerHeightsMeters, radiusMeters,
                startingSide, hitFraction
            )) {
            hit.distanceMeters = lerp(startDistance, endDistance, hitFraction);
            const float2 hitPatchFraction = lerp(startFraction, endFraction, hitFraction);
            hit.rawElevationOffsetMeters = interpolateSurfaceProbePatch(patch.cornerHeightsMeters, hitPatchFraction);
            hit.domainIndex = domainIndex;
            hit.cellState = sampleProbeCrosshairColumn(domainIndex, patch, hitPatchFraction, cellState);
            return true;
        }
        startDistance = endDistance;
    }
    return false;
}

int selectInitialProbeCell(float origin, float direction, float minimum, float spacing, float distance, float limit) {
    int cell = clamp(int(floor((origin + direction * distance - minimum) / spacing)), 0, 511);
    // Compare with the face time as well as the rounded coordinate near a grid boundary.
    const int enteringFace = direction < 0.0 ? cell + 1 : cell;
    if (direction != 0.0 &&
        probeBoundaryDistance(origin, direction, minimum + float(enteringFace) * spacing, limit) > distance) {
        cell = clamp(cell + (direction < 0.0 ? 1 : -1), 0, 511);
    }
    return cell;
}

bool traceProbeGridRegion(
    float3 rayOrigin,
    float3 rayDirection,
    uint domainIndex,
    float2 gridMinimum,
    float2 regionDistances,
    float startingSide,
    out SurfaceProbeRayHit hit
) {
    hit = (SurfaceProbeRayHit)0;
    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    int2 cell = int2(
        selectInitialProbeCell(rayOrigin.x, rayDirection.x, gridMinimum.x, spacingMeters, regionDistances.x, regionDistances.y),
        selectInitialProbeCell(rayOrigin.y, rayDirection.y, gridMinimum.y, spacingMeters, regionDistances.x, regionDistances.y)
    );
    const int2 cellStep = int2(rayDirection.x < 0.0 ? -1 : 1, rayDirection.y < 0.0 ? -1 : 1);
    const int2 exitFaceOffset = max(cellStep, 0);
    float entryDistance = regionDistances.x;
    // Amanatides & Woo (1987). Advance cell indices without a ray-distance epsilon, preserving
    // corner intervals resolved by FP32. A 512×512 grid permits at most 1024 cell visits.
    for (uint visit = 0u; visit < 2u * kDomainDimension; ++visit) {
        if (any(cell < 0) || any(cell >= int(kDomainDimension))) {
            break;
        }
        const float2 boundary = gridMinimum + float2(cell + exitFaceOffset) * spacingMeters;
        const float eastDistance = probeBoundaryDistance(rayOrigin.x, rayDirection.x, boundary.x, regionDistances.y);
        const float northDistance = probeBoundaryDistance(rayOrigin.y, rayDirection.y, boundary.y, regionDistances.y);
        const float exitDistance = min(regionDistances.y, min(eastDistance, northDistance));
        if (exitDistance > entryDistance && traceProbeCell(
                rayOrigin, rayDirection, domainIndex, cell, gridMinimum, float2(entryDistance, exitDistance),
                startingSide, hit
            )) {
            return true;
        }
        if (exitDistance >= regionDistances.y) {
            break;
        }
        if (eastDistance <= northDistance) {
            cell.x += cellStep.x;
        }
        if (northDistance <= eastDistance) {
            cell.y += cellStep.y;
        }
        entryDistance = max(entryDistance, exitDistance);
    }
    return false;
}

bool traceVerticalSurfaceProbe(float3 rayOrigin, float directionUp, float maximumDistance, out SurfaceProbeRayHit hit) {
    hit = (SurfaceProbeRayHit)0;
    const float outerHalfSpan = 256.0 * uniforms.domainSpacingsMeters[3];
    const float2 outerRemainder = float2(uniforms.domainRemainderEastMeters[3], uniforms.domainRemainderNorthMeters[3]);
    if (any(rayOrigin.xy < -outerHalfSpan - outerRemainder) || any(rayOrigin.xy > outerHalfSpan - outerRemainder)) {
        return false;
    }

    uint domainIndex;
    SurfaceCellState cellState;
    float2 hitPatchFraction;
    const SurfaceHeightPatch patch = readSurfaceHeightPatchAtPoint(rayOrigin.xy, cellState, domainIndex, hitPatchFraction);
    const float curvatureDropMeters = computeCurvatureDropMeters(rayOrigin.x, rayOrigin.y, uniforms.rayOriginMeters.w);
    float rawHeightMeters = interpolateSurfaceProbePatch(patch.cornerHeightsMeters, hitPatchFraction);
    float heightMeters = rawHeightMeters - curvatureDropMeters;
    if (probeUsesDetailedLiquidTop(domainIndex, cellState)) {
        heightMeters = readDetailedLiquidTopHeightAtPoint(rayOrigin.xy, rawHeightMeters);
        rawHeightMeters = heightMeters + curvatureDropMeters;
    }
    if (directionUp == 0.0) {
        return false;
    }
    const float hitDistance = (heightMeters - rayOrigin.z) / directionUp;
    if (hitDistance < 0.0 || hitDistance > maximumDistance) {
        return false;
    }
    hit.distanceMeters = hitDistance;
    hit.rawElevationOffsetMeters = rawHeightMeters;
    hit.domainIndex = domainIndex;
    hit.cellState = sampleProbeCrosshairColumn(domainIndex, patch, hitPatchFraction, cellState);
    return true;
}

bool traceSurfaceProbeRay(
    float3 rayOrigin,
    float3 rayDirection,
    float maximumDistance,
    uint workerIndex,
    out SurfaceProbeRayHit hit
) {
    hit = (SurfaceProbeRayHit)0;
    float2 gridMinimum[4];
    float2 domainDistances[4];
    for (uint domainIndex = 0u; domainIndex < 4u; ++domainIndex) {
        const float halfSpanMeters = 256.0 * uniforms.domainSpacingsMeters[domainIndex];
        const float2 remainderMeters = float2(
            uniforms.domainRemainderEastMeters[domainIndex], uniforms.domainRemainderNorthMeters[domainIndex]
        );
        gridMinimum[domainIndex] = -halfSpanMeters - remainderMeters;
        const float2 gridMaximum = halfSpanMeters - remainderMeters;
        // The outermost edge remains probeable for rays along the seam. Inner seams use the
        // next coarser domain when the ray lies exactly on a footprint edge.
        const bool includeBoundary = domainIndex == 3u;
        const float2 eastDistances = intersectProbeSlab(
            rayOrigin.x, rayDirection.x, gridMinimum[domainIndex].x, gridMaximum.x, maximumDistance, includeBoundary
        );
        const float2 northDistances = intersectProbeSlab(
            rayOrigin.y, rayDirection.y, gridMinimum[domainIndex].y, gridMaximum.y, maximumDistance, includeBoundary
        );
        domainDistances[domainIndex] = float2(max(eastDistances.x, northDistances.x), min(eastDistances.y, northDistances.y));
    }

    float startDistance = 0.0;
    const float endDistance = min(maximumDistance, domainDistances[3].y);
    if (startDistance < domainDistances[3].x || startDistance >= endDistance) {
        return false;
    }
    // All workers must trace from the same side of the surface, even after a cell, domain,
    // or work partition boundary. A change of side at a discontinuity still hits its riser.
    if (workerIndex == 0u) {
        uint startingDomain;
        float2 startingFraction;
        SurfaceCellState startingCell;
        const SurfaceHeightPatch patch = readSurfaceHeightPatchAtPoint(
            rayOrigin.xy, startingCell, startingDomain, startingFraction
        );
        const float surfaceHeightMeters = probeUsesDetailedLiquidTop(startingDomain, startingCell)
            ? readDetailedLiquidTopHeightAtPoint(rayOrigin.xy, patch.cornerHeightsMeters.x)
            : interpolateSurfaceProbePatch(patch.cornerHeightsMeters, startingFraction) -
                computeCurvatureDropMeters(rayOrigin.x, rayOrigin.y, uniforms.rayOriginMeters.w);
        sharedProbeStartingSide = rayOrigin.z < surfaceHeightMeters ? -1.0 : 1.0;
    }
    GroupMemoryBarrierWithGroupSync();
    const float startingSide = sharedProbeStartingSide;

    // Four nested footprints yield at most seven contiguous single-owner sections along a ray.
    for (uint region = 0u; region < 7u && startDistance < endDistance; ++region) {
        float stopDistance = endDistance;
        uint ownerDomain = 3u;
        for (uint domainIndex = 0u; domainIndex < 3u; ++domainIndex) {
            const float2 footprint = domainDistances[domainIndex];
            if (footprint.x >= footprint.y || startDistance >= footprint.y) {
                continue;
            }
            if (startDistance >= footprint.x) {
                ownerDomain = domainIndex;
                stopDistance = min(stopDistance, footprint.y);
                break;
            }
            stopDistance = min(stopDistance, footprint.x);
        }
        // Give ordered pieces of this section to the workgroup. Small sections use fewer
        // workers to keep short crosshair rays from visiting the same cells repeatedly.
        const float spacingMeters = uniforms.domainSpacingsMeters[ownerDomain];
        const float maximumHorizontalDirection = max(abs(rayDirection.x), abs(rayDirection.y));
        const float longestAxisCells = (stopDistance - startDistance) * maximumHorizontalDirection / spacingMeters;
        const uint workerCount = clamp(
            uint(ceil(longestAxisCells / kTargetProbeCellsPerWorker)), 1u, kSurfaceProbeWorkgroupSize
        );
        SurfaceProbeRayHit workerHit = (SurfaceProbeRayHit)0;
        if (workerIndex < workerCount) {
            const float2 workerFractions = float2(workerIndex, workerIndex + 1u) / float(workerCount);
            float2 workerDistances = lerp(float2(startDistance), float2(stopDistance), workerFractions);
            // Interior edges coincide between workers. Use the original outer edges so roundoff
            // in start + (stop - start) cannot leave a gap before the next domain.
            if (workerIndex == 0u) {
                workerDistances.x = startDistance;
            }
            if (workerIndex + 1u == workerCount) {
                workerDistances.y = stopDistance;
            }
            const bool found = traceProbeGridRegion(
                rayOrigin, rayDirection, ownerDomain, gridMinimum[ownerDomain], workerDistances, startingSide, workerHit
            );
            sharedProbeHitDistances[workerIndex] = found ? workerHit.distanceMeters : maximumDistance + 1.0;
        }
        GroupMemoryBarrierWithGroupSync();
        if (workerIndex == 0u) {
            uint firstWorker = kSurfaceProbeWorkgroupSize;
            float firstDistance = maximumDistance + 1.0;
            for (uint candidate = 0u; candidate < workerCount; ++candidate) {
                if (sharedProbeHitDistances[candidate] < firstDistance) {
                    firstDistance = sharedProbeHitDistances[candidate];
                    firstWorker = candidate;
                }
            }
            sharedFirstProbeHitWorker = firstWorker;
        }
        GroupMemoryBarrierWithGroupSync();
        if (sharedFirstProbeHitWorker < kSurfaceProbeWorkgroupSize) {
            if (workerIndex == sharedFirstProbeHitWorker) {
                sharedFirstProbeHit = workerHit;
            }
            GroupMemoryBarrierWithGroupSync();
            if (workerIndex == 0u) {
                hit = sharedFirstProbeHit;
            }
            return true;
        }
        startDistance = stopDistance;
    }
    return false;
}
