#pragma once
#include "world-material/schema/MaterialIdentity.hpp"
#include <map>
#include <vector>

namespace derivean::world::archive {
// A transient index while streaming a checkpoint. Only identities mentioned in
// history need a stored definition, all live portions must be unique.
struct RecordedOwners {
    std::map<std::uint64_t, std::pair<MaterialIdentity, std::size_t>> historical;
    std::vector<std::uint64_t> live;
};
} // namespace derivean::world::archive
