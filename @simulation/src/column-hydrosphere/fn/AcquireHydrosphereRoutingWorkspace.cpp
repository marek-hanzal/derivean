#include "column-hydrosphere/fn/HydrosphereRoutingWorkspace.hpp"

namespace derivean::simulation::columnHydrosphere::detail {

HydrosphereRoutingWorkspace& acquireThreadLocalHydrosphereRoutingWorkspace() noexcept {
    thread_local HydrosphereRoutingWorkspace workspace{};
    return workspace;
}

} // namespace derivean::simulation::columnHydrosphere::detail
