#pragma once

#include "grid/type/GridRemap.hpp"

namespace derivean::grid::detail {

void buildOverlapPair(const IcoGrid& src, const IcoGrid& dst,
                      RemapOverlapCsr& srcToDst, RemapOverlapCsr& dstToSrc);

BoundaryEdgeMap buildBoundaryEdgeMap(const IcoGrid& coarse, const IcoGrid& fine,
                                     const RemapOverlapCsr& coarseToFine);

} // namespace derivean::grid::detail
