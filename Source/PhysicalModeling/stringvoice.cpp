#include "stringvoice.h"
#include <algorithm>
#include "dsp.h"

using namespace daisysp;

void StringVoice::Init(float sample_rate)
{
    sample_rate_ = sample_rate;

    excitation_filter_.Init(sample_rate);
    string_.Init(sample_rate_);
    dust_.Init();
    remaining_noise_samples_ = 0;
    trig_                    = false;
    dirty_                   = true;

    SetSustain(false);
    SetFreq(440.f);
    SetAccent(.8f);
    SetStructure(.7f);
    SetBrightness(.2f);
    SetDamping(.7f);
}

void StringVoice::Reset()
{
    string_.Reset();
}

void StringVoice::SetSustain(bool sustain)
{
    dirty_ |= sustain != sustain_;
    sustain_ = sustain;
}

void StringVoice::Trig()
{
    trig_ = true;
}

void StringVoice::SetFreq(float freq)
{
    string_.SetFreq(freq);
    f0_ = freq / sample_rate_;
    f0_ = fclamp(f0_, 0.f, .25f);
    dirty_ = true;
}

void StringVoice::SetAccent(float accent)
{
    accent_ = fclamp(accent, 0.f, 1.f);
    dirty_  = true;
}

void StringVoice::SetStructure(float structure)
{
    structure = fclamp(structure, 0.f, 1.f);
    const float non_linearity
        = structure < 0.24f
              ? (structure - 0.24f) * 4.166f
              : (structure > 0.26f ? (structure - 0.26f) * 1.35135f : 0.0f);
    string_.SetNonLinearity(non_linearity);
}

void StringVoice::SetBrightness(float brightness)
{
    brightness_ = fclamp(brightness, 0.f, 1.f);
    density_    = brightness_ * brightness_;
    dirty_      = true;
}

void StringVoice::SetDamping(float damping)
{
    damping_ = fclamp(damping, 0.f, 1.f);
    dirty_   = true;
}

float StringVoice::GetAux()
{
    return aux_;
}

float StringVoice::Process(bool trigger)
{
    const bool changed = dirty_;
    if(dirty_)
    {
        dirty_ = false;
        bright_ = brightness_ + .25f * accent_ * (1.f - brightness_);
        string_.SetBrightness(bright_);
        string_.SetDamping(damping_ + .25f * accent_ * (1.f - damping_));

        const float dust_f = 0.00005f + 0.99995f * density_ * density_;
        dust_.SetDensity(dust_f);
        dust_gain_ = (8.0f - dust_f * 6.0f) * accent_;
    }

    // Synthesize excitation signal.
    if(trigger || trig_ || (sustain_ && changed))
    {
        trig_ = false;
        const float cutoff
            = 4.0f * f0_
              * FastExp2(6.0f * (bright_ * (2.0f - bright_) - 0.5f));
        excitation_filter_.SetNormalized(cutoff, sustain_ ? 1.0f : 0.5f);
        remaining_noise_samples_
            = static_cast<size_t>(1.0f / fmax(f0_, 1.0e-6f));
    }
    float temp = 0.f;

    if(sustain_)
    {
        temp = dust_.Process() * dust_gain_;
    }
    else if(remaining_noise_samples_)
    {
        temp = 2.0f * FastRand() * kRandFrac - 1.0f;
        remaining_noise_samples_--;
    }

    aux_ = excitation_filter_.ProcessLow(temp);

    return string_.Process(aux_);
}
