#pragma once

#include "sphere/type/IcoGrid.hpp"

namespace derivean::sim {

// Builds an icosahedral dual Voronoi grid of subdivision `level` (0..7).
// Level 5 = 10,242 cells (~223 km), Level 6 = 40,962 cells (~111 km), Level 7 = 163,842 cells (~56 km).
IcoGrid makeIcoGrid(int level);

// Exact nearest Voronoi cell to unit direction `dir` (greedy hill-climb on the Delaunay graph,
// guaranteed globally optimal because dot(dir, x) is unimodal on S²). Pass `hint >= 0` for O(1) lookup.
int32_t locateCell(const IcoGrid& grid, geometry::Vec3 dir, int32_t hint = -1);

// Same as locateCell when `unitDir` is already normalized (avoids redundant sqrt+div).
int32_t locateCellUnit(const IcoGrid& grid, geometry::Vec3 unitDir, int32_t hint = -1);

// Containing primal triangle and non-negative barycentric weights summing to 1, C⁰ continuous everywhere.
// When faceOut is non-null, writes the containing coarse primal triangle index in O(1).
TriangleSample locateTriangle(const IcoGrid& grid, geometry::Vec3 dir, int32_t hint = -1, int32_t* faceOut = nullptr);

// Same as locateTriangle when `unitDir` is already normalized, with optional O(1) `lastCoarseFace` cache check.
TriangleSample locateTriangleUnit(const IcoGrid& grid, geometry::Vec3 unitDir, int32_t hint = -1,
                                  int32_t* faceOut = nullptr, int32_t lastCoarseFace = -1);

// Barycentric interpolation of a per-cell scalar field at a TriangleSample.
template <class T>
inline double sampleField(const std::vector<T>& field, const TriangleSample& s) {
    return s.w[0] * double(field[size_t(s.v[0])]) + s.w[1] * double(field[size_t(s.v[1])]) + s.w[2] * double(field[size_t(s.v[2])]);
}

} // namespace derivean::sim
