#pragma once

#include "grid/type/GridRemap.hpp"

namespace derivean::grid::detail {

void buildOverlapPair(const IcoGrid& src, const IcoGrid& dst,
                      RemapOverlapCsr& srcToDst, RemapOverlapCsr& dstToSrc);

} // namespace derivean::grid::detail
