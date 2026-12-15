#include "voxel-render/FlightVoxelInterface.slang"

[shader("fragment")]
void fragmentMain(FlightVoxelVaryings input) {
    // When near clips an entry, the first same-source voxel wall can be an
    // exit. Keep its actual depth so a later step cannot become the entry.
    if (!matchesFlightInterface(input, input.clipPosition.xy * inverseTargetSize.xy, true)) {
        discard;
    }
}
