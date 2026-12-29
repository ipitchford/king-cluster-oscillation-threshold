// The five ranges of depth outside [1.5, 2.5], and the constants that differ between them.
// The number of the range is given to the compiler: -DRANGE=0 to -DRANGE=4. The value 5 is for witness.cpp.
#pragma once
constexpr int DEGREE=RANGE==5?64:24; // of the partial sum of the series B
// Slab i of a range is [ORIGIN+i*WIDTH, ORIGIN+(i+1)*WIDTH].
// SERIES: largest argument of the series B, and the factor on its last term that covers the tail.
// EXPO: the same for the exponential. RADIUS: bound for the radius of the cluster in the loops.
// CAP1, CAP2: bounds for the derivatives in depth of P' and P'' in the first-exit argument.
// INSIDE, OUTSIDE: distances from the maximum of h, in x*x, beyond which quotients are formed directly.
// TAU: bound for the logarithmic derivative of H. TABLE: largest index of the table of factors, in 16ths.
#if RANGE==0
constexpr double ORIGIN=0,WIDTH=1/64.,SERIES=3.05,SERIES_TAIL=1.125,EXPO=4,EXPO_TAIL=1.25;
constexpr double CAP1=5,CAP2=20,INSIDE=6,OUTSIDE=20,TAU=.3,PRIME=150;
constexpr int rows=96,RADIUS=10,TABLE=14;
#include "fits0.h"
#include "profiles0.h"
#elif RANGE==1
constexpr double ORIGIN=2.5,WIDTH=1/128.,SERIES=3.05,SERIES_TAIL=1.125,EXPO=4,EXPO_TAIL=1.25;
constexpr double CAP1=5,CAP2=20,INSIDE=8,OUTSIDE=24,TAU=.3,PRIME=150;
constexpr int rows=64,RADIUS=10,TABLE=9;
#include "fits1.h"
#include "profiles1.h"
#elif RANGE==2
constexpr double ORIGIN=3,WIDTH=1/64.,SERIES=4.1,SERIES_TAIL=1.2,EXPO=7,EXPO_TAIL=1.4;
constexpr double CAP1=15,CAP2=80,INSIDE=8,OUTSIDE=24,TAU=.5,PRIME=2000;
constexpr int rows=64,RADIUS=12,TABLE=9;
#include "fits2.h"
#include "profiles2.h"
#elif RANGE==3
constexpr double ORIGIN=4,WIDTH=1/128.,SERIES=5.1,SERIES_TAIL=1.25,EXPO=10,EXPO_TAIL=1.75;
constexpr double CAP1=50,CAP2=512,INSIDE=18,OUTSIDE=36,TAU=.65,PRIME=2000;
constexpr int rows=128,RADIUS=16,TABLE=7;
#include "fits3.h"
#include "profiles3.h"
#elif RANGE==4
constexpr double ORIGIN=5,WIDTH=1/128.,SERIES=6.1,SERIES_TAIL=1.3,EXPO=14,EXPO_TAIL=2.5;
constexpr double CAP1=160,CAP2=2048,INSIDE=36,OUTSIDE=72,TAU=.9,PRIME=2000;
constexpr int rows=128,RADIUS=24,TABLE=5;
#include "fits4.h"
#include "profiles4.h"
#elif RANGE==5
constexpr double SERIES=13,SERIES_TAIL=1.25;
#else
#error RANGE must be 0 to 5
#endif
