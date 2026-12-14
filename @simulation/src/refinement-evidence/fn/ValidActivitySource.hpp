#pragma once
#include "refinement-evidence/schema/ActivitySource.hpp"

namespace derivean::simulation::refinement {
[[nodiscard]] constexpr bool validActivitySource(ActivitySource source) {
    switch (source) {
    case ActivitySource::materialRange:
    case ActivitySource::interfaceLoad:
    case ActivitySource::incomingTransfer:
    case ActivitySource::internalEvolution:
        return true;
    }
    return false;
}
} // namespace derivean::simulation::refinement
