#pragma once

#include <string_view>
#include <utility>
#include <vector>

namespace derivean::application::test {

struct GpuContractResults {
    bool passed = true;
    std::vector<std::pair<std::string_view, bool>> timings;
};

} // namespace derivean::application::test
