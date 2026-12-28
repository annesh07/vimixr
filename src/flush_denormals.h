// Treats denormal numbers (below about 2.2e-308) as zero inside a scope, on
// x86 processors, where arithmetic on them is about 100 times slower. The
// previous state of the floating-point unit is restored at the end of the
// scope. Results change by less than 1e-307 in absolute value.
#ifndef VIMIXR_FLUSH_DENORMALS_H
#define VIMIXR_FLUSH_DENORMALS_H

#if defined(__SSE2__) || defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
class FlushDenormals {
public:
  FlushDenormals() : old_(_mm_getcsr()) { _mm_setcsr(old_ | 0x8040); }
  ~FlushDenormals() { _mm_setcsr(old_); }
private:
  unsigned int old_;
};
#else
class FlushDenormals {
public:
  FlushDenormals() {}
};
#endif

#endif
