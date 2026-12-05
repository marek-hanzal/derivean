#pragma once

#include "geometry/type/CubedSphere.hpp"
#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::geometry {

// Equiangular mapping (Ronchi, Iacono & Paolucci 1996, doi:10.1006/jcph.1996.0047):
// u = tan((pi / 4) * xi), xi = (4 / pi) * atan(u), evaluated via CORE-MATH exact functions.
double equiangularToTangent(double coord) noexcept;
double tangentToEquiangular(double tangent) noexcept;

// Exact forward and inverse projections between S^2 unit directions and cubed-sphere (face, xi, eta).
Vec3 faceUVToUnit(uint8_t face, double u, double v) noexcept;
Vec3 faceXiEtaToUnit(uint8_t face, double xi, double eta) noexcept;
FaceXiEta unitToFaceXiEta(Vec3 unitDir) noexcept;

// Projects `unitDir` onto a specific face's extended equiangular plane (continuous across face edges
// and cube corners for tile apron sampling; returns face=FaceCount if on the opposite hemisphere).
FaceXiEta projectUnitToFace(Vec3 unitDir, uint8_t face) noexcept;

// Quadtree hierarchy navigation.
TileKey tileParent(TileKey key) noexcept;
TileKey tileChild(TileKey key, uint8_t quadrant) noexcept;
std::array<TileKey, 4> tileChildren(TileKey key) noexcept;
TileKey tileAncestor(TileKey key, uint8_t targetLevel) noexcept;
bool isTileAncestor(TileKey ancestor, TileKey descendant) noexcept;
TileKey tileKeyForUnitDir(Vec3 unitDir, uint8_t targetLevel) noexcept;

// Equiangular bounds, 3D ECEF node coordinates (including seamless apron across cube edges & corners),
// spherical cell area (steradians), and great-circle radius (metres).
TileBounds tileBounds(TileKey key) noexcept;
Vec3 tileCenterUnit(TileKey key) noexcept;
std::array<Vec3, 4> tileCornerUnits(TileKey key) noexcept;
Vec3 tileGridNodeUnit(TileKey key, int ix, int iz, int intervals) noexcept;
double tileSphericalArea(TileKey key) noexcept;
double tileChordRadiusM(TileKey key) noexcept;

// Unique same-level adjacent tiles around `key` (8 on interior/edges, 7 at the 8 cube corners).
std::vector<TileKey> tileAdjacentKeys(TileKey key);

} // namespace derivean::geometry
