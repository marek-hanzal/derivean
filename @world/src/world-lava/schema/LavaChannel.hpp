#pragma once

namespace derivean::world {

// Fill in the untapered reach of the fissure. The bottom rises from the
// unfilled floor. A gap and a supported roof can remain above it.
struct LavaChannel {
    double fillMeters{};
    double gapMeters{};
    double roofMeters{};
};

} // namespace derivean::world
