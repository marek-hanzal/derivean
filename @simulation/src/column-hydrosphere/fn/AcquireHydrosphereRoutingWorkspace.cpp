#include "column-hydrosphere/fn/HydrosphereRoutingWorkspace.hpp"

#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

namespace derivean::simulation::columnHydrosphere::detail {

HydrosphereRoutingWorkspace& acquireThreadLocalHydrosphereRoutingWorkspace() noexcept {
    thread_local scratchMemory::ManagedThreadLocalScratch<HydrosphereRoutingWorkspace> workspace{};
    return workspace.get();
}

} // namespace derivean::simulation::columnHydrosphere::detail
