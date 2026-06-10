#pragma once

namespace qtensor {

void configure_parallel_runtime(int workers, bool parallel_operator = false);
int parallel_runtime_workers();
int operator_runtime_workers();
const char* parallel_runtime_backend();

}  // namespace qtensor
