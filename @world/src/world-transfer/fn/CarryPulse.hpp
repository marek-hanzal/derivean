#pragma once
#include "world-layout/schema/MaterialLayout.hpp"
#include "world-transfer/schema/Parcel.hpp"

namespace derivean::world::transfer {

bool withdrawPulses(MaterialLayout& layout, VolumeAddress root, Parcel& parcel);
bool carryPulses(ParcelComponent& component);
bool depositPulses(MaterialInsert& insert, MaterialTransferEvent& event, std::vector<FacePulse>& pulses,
                   std::optional<double> upperRadiusMeters);

} // namespace derivean::world::transfer
