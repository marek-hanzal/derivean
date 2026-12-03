#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

struct IcoGrid;

struct SphereDetailAnchor {
    int32_t owner{-1};     // nearest coarse vertex, with index breaking exact ties
    int32_t triangle{-1};  // the coarse face supplies the three interpolation vertices
    double weightB{};
    double weightC{};
};

struct SphereDetailSplit {
    std::array<int32_t, 3> edgeMidpoints; // AB, BC and CA of the coarse face
    std::array<std::array<int32_t, 3>, 4> childMidpoints;
};

struct SphereDetailGrid {
    std::shared_ptr<const IcoGrid> coarse;
    double meanSpacing{};                    // m, sqrt(4πR² / vertex count)
    double layerGuard{};                    // lower bound on coarse/fine interpolation weight ratios
    std::vector<geometry::Vec3> centre;
    std::vector<double> area;                 // m², one third of the area of each incident fine triangle
    std::vector<std::array<int32_t, 6>> neighbors; // -1 in the unused pentagon slot
    std::vector<std::array<float, 6>> inverseDistance; // 1/m, in neighbor order
    std::vector<SphereDetailAnchor> anchors;
    std::vector<int32_t> ownerOffsets, ownedVertices; // each coarse vertex's range in ownedVertices
    std::vector<int32_t> acrossSeam;          // other coarse triangle's corner, only on a coarse edge
    std::vector<double> runoffAreaScale;    // regional Voronoi area / total owned fine area
    std::vector<SphereDetailSplit> splits;
    std::vector<double> chordLengths;         // one unnormalised midpoint length per new vertex
};

} // namespace derivean::sim
