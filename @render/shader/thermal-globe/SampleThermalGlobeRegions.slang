#pragma once

#include "thermal-globe/ThermalGlobeBuffers.slang"

struct ThermalGlobeRegionSample {
    uint nearestCell;
    uint3 triangleVertices;
    float3 barycentricWeights;
};

float3 directionFromThermalMapCoordinates(float2 longitudeLatitudeDegrees) {
    const float2 angle = radians(longitudeLatitudeDegrees);
    return float3(cos(angle.y) * cos(angle.x), sin(angle.y), -cos(angle.y) * sin(angle.x));
}

float squaredChordDistance(float3 firstDirection, float3 secondDirection) {
    const float3 delta = firstDirection - secondDirection;
    return dot(delta, delta);
}

uint readCellNeighborIndex(GlobeVoronoiCellRecord cell, uint slot) {
    return slot < 4u ? cell.neighborCellsLow[slot] : cell.neighborCellsHighAndCount[slot - 4u];
}

uint readCellIncidentEdgeIndex(GlobeVoronoiCellRecord cell, uint slot) {
    return slot < 4u ? cell.incidentEdgesLow[slot] : cell.incidentEdgesHigh[slot - 4u];
}

uint readRootHierarchyNodeIndex(uint rootIndex) {
    return uniforms.rootHierarchyNodeIndices[rootIndex >> 2u][rootIndex & 3u];
}

ThermalGlobeRegionSample sampleThermalGlobeRegion(float3 direction) {
    // Step 1: Select best root among the 20 base icosahedral faces.
    uint activeNodeIndex = readRootHierarchyNodeIndex(0u);
    float bestRootDistance = 1.0e9;
    for (uint rootSlot = 0u; rootSlot < 20u; ++rootSlot) {
        const uint candidateNode = readRootHierarchyNodeIndex(rootSlot);
        const float distance = squaredChordDistance(direction, loadGlobeHierarchyNode(candidateNode).centroidAndLeafFlag.xyz);
        if (distance < bestRootDistance) {
            bestRootDistance = distance;
            activeNodeIndex = candidateNode;
        }
    }

    // Step 2: Descend 4-ary geodesic hierarchy in O(log(totalCellCount)).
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
    float signedVolume0 = 0.0;
    float signedVolume1 = 0.0;
    float signedVolume2 = 0.0;
    for (uint walkStep = 0u; walkStep < 24u; ++walkStep) {
        const GlobeDelaunayTriangleRecord triangle = loadGlobeDelaunayTriangle(currentTriangleIndex);
        const float3 vertex0 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.x).directionAndAngularRadius.xyz;
        const float3 vertex1 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.y).directionAndAngularRadius.xyz;
        const float3 vertex2 = loadGlobeCellTopology(triangle.vertexIndicesAndPadding.z).directionAndAngularRadius.xyz;

        signedVolume0 = dot(direction, cross(vertex0, vertex1 - vertex0));
        signedVolume1 = dot(direction, cross(vertex1, vertex2 - vertex1));
        signedVolume2 = dot(direction, cross(vertex2, vertex0 - vertex2));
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

    const GlobeDelaunayTriangleRecord matchedTriangle = loadGlobeDelaunayTriangle(currentTriangleIndex);
    const float weight0 = max(0.0, signedVolume1);
    const float weight1 = max(0.0, signedVolume2);
    const float weight2 = max(0.0, signedVolume0);
    const float weightSum = weight0 + weight1 + weight2;
    const float3 barycentricWeights = weightSum > 1.0e-12
        ? float3(weight0, weight1, weight2) / weightSum
        : float3(1.0, 0.0, 0.0);

    // Step 4: Pick the nearest Voronoi cell and verify against 1-ring neighbors.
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

    ThermalGlobeRegionSample result;
    result.nearestCell = nearestCell;
    result.triangleVertices = matchedTriangle.vertexIndicesAndPadding.xyz;
    result.barycentricWeights = barycentricWeights;
    return result;
}

uint locateThermalGlobeRegion(float3 direction) {
    return sampleThermalGlobeRegion(direction).nearestCell;
}
