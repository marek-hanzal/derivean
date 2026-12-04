#pragma once

#include "grid/type/IcoGrid.hpp"
#include "planet/fn/GlobeMesh.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::planet {

struct GlobeTopology {
    int32_t coarseCells{};
    size_t coarseTris{};
    size_t coarseEdges{};
    geometry::Vec3 firstCentre{};
    geometry::Vec3 lastCentre{};
    std::vector<geometry::Vec3> verts;
    std::vector<std::array<uint32_t, 3>> tris;
    std::vector<uint32_t> indices;
    std::vector<grid::TriangleSample> samples;
    std::vector<int32_t> coarseFace;
    std::vector<uint32_t> triHead;
    std::vector<uint32_t> triList;
    std::vector<std::array<uint32_t, 6>> nbVert;
    std::vector<std::array<float, 6>> nbInvDist;
    std::vector<uint8_t> nbDeg;
};

void buildGlobeAdjacency(GlobeTopology& topo);
std::shared_ptr<const GlobeTopology> cachedGlobeTopology(const grid::IcoGrid& grid, int subdivideSteps);

void computeGlobeNormalsAndTpi(GlobeMeshData& mesh, const GlobeTopology& topo,
                               std::span<const float> fineValley, std::span<const float> fineRidge,
                               core::Workers* workers);

} // namespace derivean::planet
