#pragma once

#include "thermal-globe/ThermalGlobeBuffers.slang"

float3 directionFromThermalMapCoordinates(float2 latitudeLongitudeDegrees) {
    const float2 angle = radians(latitudeLongitudeDegrees);
    return float3(cos(angle.y) * cos(angle.x), sin(angle.y), -cos(angle.y) * sin(angle.x));
}

float squaredChordDistance(float3 firstDirection, float3 secondDirection) {
    const float3 displacement = firstDirection - secondDirection;
    return dot(displacement, displacement);
}

uint readCellNeighborIndex(GlobeVoronoiCellRecord cell, uint neighborSlot) {
    return neighborSlot < 4u ? cell.neighborCellsLow[neighborSlot] : cell.neighborCellsHighAndCount[neighborSlot - 4u];
}

uint readCellIncidentEdgeIndex(GlobeVoronoiCellRecord cell, uint neighborSlot) {
    return neighborSlot < 4u ? cell.incidentEdgesLow[neighborSlot] : cell.incidentEdgesHigh[neighborSlot - 4u];
}

// O(log N) hierarchical geodesic descent followed by Delaunay triangle walking
// (Devillers, Pion & Teillaud 2002) and 1-ring Voronoi verification.
uint locateThermalGlobeRegion(float3 direction) {
    const uint totalCellCount = uniforms.regionalGridCountsAndFlags.x;
    if (totalCellCount == 0u) {
        return 0u;
    }

    // Step 1: Select best of the 20 icosahedral root triangles in O(1).
    uint activeNodeIndex = uniforms.rootHierarchyNodeIndices[0].x;
    float bestRootDistance = 1.0e9;
    for (uint rootSlot = 0u; rootSlot < 20u; ++rootSlot) {
        const uint candidateNode = uniforms.rootHierarchyNodeIndices[rootSlot / 4u][rootSlot % 4u];
        const float distance = squaredChordDistance(direction, loadGlobeHierarchyNode(candidateNode).centroidAndLeafFlag.xyz);
        if (distance < bestRootDistance) {
            bestRootDistance = distance;
            activeNodeIndex = candidateNode;
        }
    }

    // Step 2: Descend the 4-ary geodesic hierarchy in O(log(totalCellCount)).
    for (uint depth = 0u; depth < 12u; ++depth) {
        const GlobeHierarchyNodeRecord node = loadGlobeHierarchyNode(activeNodeIndex);
        if (node.centroidAndLeafFlag.w > 0.5) {
            break;
        }
        uint bestChild = node.childOrLeafIndices.x;
        float bestChildDistance = 1.0e9;
        for (uint childSlot = 0u; childSlot < 4u; ++childSlot) {
            const uint candidateChild = node.childOrLeafIndices[childSlot];
            const float distance = squaredChordDistance(direction, loadGlobeHierarchyNode(candidateChild).centroidAndLeafFlag.xyz);
            if (distance < bestChildDistance) {
                bestChildDistance = distance;
                bestChild = candidateChild;
            }
        }
        activeNodeIndex = bestChild;
    }

    // Step 3: Walk dual Delaunay triangles to the exact containing spherical triangle.
    uint currentTriangleIndex = loadGlobeHierarchyNode(activeNodeIndex).childOrLeafIndices.x;
    for (uint walkStep = 0u; walkStep < 24u; ++walkStep) {
        const GlobeDelaunayTriangleRecord triangle = loadGlobeDelaunayTriangle(currentTriangleIndex);
        const float3 vertex0 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.x).directionAndAngularRadius.xyz;
        const float3 vertex1 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.y).directionAndAngularRadius.xyz;
        const float3 vertex2 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.z).directionAndAngularRadius.xyz;

        // Subtract before cross product to preserve float32 chord precision at high subdivision levels.
        const float signedVolume0 = dot(direction, cross(vertex0, vertex1 - vertex0));
        const float signedVolume1 = dot(direction, cross(vertex1, vertex2 - vertex1));
        const float signedVolume2 = dot(direction, cross(vertex2, vertex0 - vertex2));
        if (signedVolume0 >= -1.0e-7 && signedVolume1 >= -1.0e-7 && signedVolume2 >= -1.0e-7) {
            break;
        }
        if (signedVolume0 <= signedVolume1 && signedVolume0 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndicesAndPadding.x;
        } else if (signedVolume1 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndicesAndPadding.y;
        } else {
            currentTriangleIndex = triangle.neighborTriangleIndicesAndPadding.z;
        }
    }

    // Step 4: Pick the nearest of the 3 Delaunay vertices and verify against its 1-ring Voronoi neighbors.
    const GlobeDelaunayTriangleRecord matchedTriangle = loadGlobeDelaunayTriangle(currentTriangleIndex);
    uint nearestCell = matchedTriangle.vertexIndicesAndPadding.x;
    float bestCellDistance = squaredChordDistance(direction, loadGlobeCellTopology(nearestCell).directionAndAngularRadius.xyz);
    for (uint cornerSlot = 1u; cornerSlot < 3u; ++cornerSlot) {
        const uint candidateCell = matchedTriangle.vertexIndicesAndPadding[cornerSlot];
        const float distance = squaredChordDistance(direction, loadGlobeCellTopology(candidateCell).directionAndAngularRadius.xyz);
        if (distance < bestCellDistance) {
            bestCellDistance = distance;
            nearestCell = candidateCell;
        }
    }

    for (uint refineStep = 0u; refineStep < 4u; ++refineStep) {
        const GlobeVoronoiCellRecord currentCell = loadGlobeCellTopology(nearestCell);
        const uint neighborCount = currentCell.neighborCellsHighAndCount.z;
        uint improvedCell = nearestCell;
        for (uint neighborSlot = 0u; neighborSlot < neighborCount; ++neighborSlot) {
            const uint neighborCell = readCellNeighborIndex(currentCell, neighborSlot);
            const float distance = squaredChordDistance(direction, loadGlobeCellTopology(neighborCell).directionAndAngularRadius.xyz);
            if (distance < bestCellDistance) {
                bestCellDistance = distance;
                improvedCell = neighborCell;
            }
        }
        if (improvedCell == nearestCell) {
            break;
        }
        nearestCell = improvedCell;
    }

    return nearestCell;
}
