#include <random>
#include "dsp.h"
#include "clockednoise.h"

using namespace daisysp;

void ClockedNoise::Init(float sample_rate)
{
    sample_rate_ = sample_rate;

    phase_       = 0.0f;
    sample_      = 0.0f;
    next_sample_ = 0.0f;
    frequency_   = 0.001f;
}

void ClockedNoise::SetFreq(float freq)
{
    freq       = freq / sample_rate_;
    freq       = fclamp(freq, 0.0f, 1.0f);
    frequency_ = freq;
}

void ClockedNoise::Sync()
{
    phase_ = 1.0f;
}