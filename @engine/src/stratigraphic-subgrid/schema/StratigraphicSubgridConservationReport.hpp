#pragma once

#include <cstdint>

namespace derivean::engine::stratigraphicSubgrid {

// Exact per-constituent solid and pore-fluid conservation audit produced during subgrid construction.
struct StratigraphicSubgridConservationReport {
    double maximumSolidConstituentRelativeError = 0.0;
    double maximumPoreFluidRelativeError = 0.0;
    std::uint32_t verifiedColumnCount = 0U;
    std::uint32_t verifiedHorizonCount = 0U;
    bool hasNegativeMassViolation = false;
    bool hasSubpartitionViolation = false;
};

} // namespace derivean::engine::stratigraphicSubgrid
