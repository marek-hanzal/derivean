#pragma once

namespace derivean::terrain::sparseSdf {

struct ClipmapDirtyChartRectangle {
    double minimumChartX = 0.0;
    double maximumChartX = 0.0;
    double minimumChartZ = 0.0;
    double maximumChartZ = 0.0;
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
