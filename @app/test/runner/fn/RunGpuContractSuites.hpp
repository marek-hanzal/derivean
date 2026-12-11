#pragma once

#include "runner/schema/GpuContractContext.hpp"
#include "runner/schema/GpuContractResults.hpp"

namespace derivean::application::test {

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context);
GpuContractResults runFullGpuContracts(const GpuContractContext& context);
void printGpuContractSummary(const GpuContractResults& results);

} // namespace derivean::application::test
