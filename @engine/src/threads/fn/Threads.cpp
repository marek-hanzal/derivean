#include "threads/type/Threads.hpp"

#include <algorithm>
#include <thread>
#include <utility>

#if defined(__APPLE__)
#include <pthread.h>
#include <pthread/qos.h>
#include <sys/sysctl.h>
#elif defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <vector>
#endif

namespace derivean {

namespace {

#if defined(_WIN32)
// Physical cores of the highest or lowest efficiency class, or 0 when every core is of one class: a hybrid
// processor ranks its performance cores above its efficient ones, a uniform one ranks none
// (GetLogicalProcessorInformationEx, docs/credits/libraries.md).
std::pair<unsigned, unsigned> hybridCoreCounts() {
    DWORD bytes = 0;
    GetLogicalProcessorInformationEx(RelationProcessorCore, nullptr, &bytes);
    if (bytes == 0) return {0, 0};
    std::vector<char> buffer(bytes);
    auto* first = reinterpret_cast<SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(buffer.data());
    if (!GetLogicalProcessorInformationEx(RelationProcessorCore, first, &bytes)) return {0, 0};
    BYTE highest = 0, lowest = 0xff;
    unsigned atHighest = 0, atLowest = 0;
    for (DWORD at = 0; at < bytes;) {
        const auto* core = reinterpret_cast<const SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(buffer.data() + at);
        const BYTE efficiency = core->Processor.EfficiencyClass;
        if (efficiency > highest) { highest = efficiency; atHighest = 0; }
        if (efficiency == highest) ++atHighest;
        if (efficiency < lowest) { lowest = efficiency; atLowest = 0; }
        if (efficiency == lowest) ++atLowest;
        at += core->Size;
    }
    return highest > lowest ? std::pair<unsigned, unsigned>{atHighest, atLowest} : std::pair<unsigned, unsigned>{0, 0};
}
#endif

} // namespace

unsigned backgroundThreads() {
#if defined(__APPLE__)
    int cores = 0;
    size_t size = sizeof cores;
    if (sysctlbyname("hw.perflevel0.physicalcpu", &cores, &size, nullptr, 0) == 0 && cores > 0) return unsigned(cores);
#elif defined(_WIN32)
    if (const auto [pCores, eCores] = hybridCoreCounts(); pCores > 0) {
        (void)eCores;
        return pCores;
    }
#endif
    const unsigned hc = std::thread::hardware_concurrency();
    return std::max(2u, hc - std::min(2u, hc));
}

unsigned efficiencyThreads() {
#if defined(__APPLE__)
    int cores = 0;
    size_t size = sizeof cores;
    if (sysctlbyname("hw.perflevel1.physicalcpu", &cores, &size, nullptr, 0) == 0 && cores > 0) {
        return std::clamp(unsigned(cores), 2u, 6u);
    }
#elif defined(_WIN32)
    if (const auto [pCores, eCores] = hybridCoreCounts(); eCores > 0) {
        (void)pCores;
        return std::clamp(eCores, 2u, 6u);
    }
#endif
    const unsigned hc = std::thread::hardware_concurrency();
    return std::clamp(hc / 2u, 2u, 4u);
}

void favourCallingThread() {
#if defined(__APPLE__)
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#elif defined(_WIN32)
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_HIGHEST);
#endif
}

void nameCallingThread(const char* name) {
    if (!name || !*name) return;
#if defined(__APPLE__)
    pthread_setname_np(name);
#else
    (void)name;
#endif
}

} // namespace derivean
