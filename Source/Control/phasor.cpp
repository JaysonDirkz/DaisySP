#include <math.h>
#include "phasor.h"
#include "dsp.h"

using namespace daisysp;

void Phasor::SetFreq(float freq)
{
    freq_ = freq;
    inc_  = freq_ * inc_scale_;
}
