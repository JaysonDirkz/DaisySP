#include <cmath>
#include "dsp.h"
#include "KarplusString.h"
#include <stdlib.h>

using namespace daisysp;

void String::Init(float sample_rate)
{
    sample_rate_ = sample_rate;
    dirty_       = true;
    frequency_   = 0.f;

    SetFreq(440.f);
    non_linearity_amount_ = .5f;
    brightness_           = .5f;
    damping_              = .5f;

    string_.Init();
    stretch_.Init();
    Reset();

    SetFreq(440.f);
    SetDamping(.8f);
    SetNonLinearity(.1f);
    SetBrightness(.5f);
}

void String::Reset()
{
    string_.Reset();
    stretch_.Reset();
    iir_damping_filter_.Init();

    dc_blocker_.Init(sample_rate_);

    dispersion_noise_ = 0.0f;
    curved_bridge_    = 0.0f;
    out_sample_[0] = out_sample_[1] = 0.0f;
    src_phase_                      = 0.0f;
}

void String::SetFreq(float freq)
{
    freq /= sample_rate_;
    freq = fclamp(freq, 0.f, .25f);
    dirty_ |= freq != frequency_;
    frequency_ = freq;
}

void String::SetNonLinearity(float non_linearity_amount)
{
    non_linearity_amount = fclamp(non_linearity_amount, 0.f, 1.f);
    dirty_ |= non_linearity_amount != non_linearity_amount_;
    non_linearity_amount_ = non_linearity_amount;
}

void String::SetBrightness(float brightness)
{
    brightness = fclamp(brightness, 0.f, 1.f);
    dirty_ |= brightness != brightness_;
    brightness_ = brightness;
}

void String::SetDamping(float damping)
{
    damping = fclamp(damping, 0.f, 1.f);
    dirty_ |= damping != damping_;
    damping_ = damping;
}

void String::Update()
{
    dirty_ = false;

    float brightness = brightness_;

    const float delay
        = fclamp(1.0f / fmax(frequency_, 1.0e-6f), 4.f, kDelayLineSize - 4.0f);
    src_ratio_ = delay * frequency_;
    if(src_ratio_ >= 0.9999f)
        src_ratio_ = 1.0f;

    float damping_cutoff
        = fmin(12.0f + damping_ * damping_ * 60.0f + brightness * 24.0f, 84.0f);
    float ratio     = FastExp2(damping_cutoff * kOneTwelfth);
    float damping_f = fmin(frequency_ * ratio, 0.499f);

    // Crossfade to infinite decay.
    if(damping_ >= 0.95f)
    {
        float to_infinite = 20.0f * (damping_ - 0.95f);
        brightness += to_infinite * (1.0f - brightness);
        damping_f += to_infinite * (0.4999f - damping_f);
        damping_cutoff += to_infinite * (128.0f - damping_cutoff);
        ratio = FastExp2(damping_cutoff * kOneTwelfth);
    }
    iir_damping_filter_.SetFrequency(damping_f);

    // The ratio is at least 2, so the angle is within the range of FastAtanHalf.
    const float damping_compensation
        = 1.f - (2.f / TWOPI_F) * FastAtanHalf(1.f / ratio);
    delay_ = delay * damping_compensation;

    const float amount = non_linearity_amount_;
    stretch_point_     = amount * (2.0f - amount) * 0.225f;
    const float stretch_correction
        = fclamp((160.0f / sample_rate_) * delay, 1.f, 2.1f);
    stretch_factor_ = (0.408f - stretch_point_ * 0.308f) * stretch_correction;

    const float noise_amount_sqrt
        = amount > 0.75f ? 4.0f * (amount - 0.75f) : 0.0f;
    noise_amount_ = noise_amount_sqrt * noise_amount_sqrt * 0.1f;
    noise_filter_ = 0.06f + 0.94f * brightness * brightness;

    bridge_curving_ = amount * amount * 0.01f;
    ap_gain_        = -0.618f * amount / (0.15f + amount);
}

template <String::StringNonLinearity non_linearity>
inline float String::ProcessInternal(const float in)
{
    float delay = delay_;
    float s     = 0.0f;

    if(non_linearity == NON_LINEARITY_DISPERSION)
    {
        const float noise = FastRand() * kRandFrac - 0.5f;
        fonepole(dispersion_noise_, noise, noise_filter_);
        delay *= 1.0f + dispersion_noise_ * noise_amount_;

        const float ap_delay   = delay * stretch_point_;
        const float main_delay = delay - ap_delay * stretch_factor_;
        if(ap_delay >= 4.0f && main_delay >= 4.0f)
        {
            s = string_.Read(main_delay);
            s = stretch_.Allpass(s, ap_delay, ap_gain_);
        }
        else
        {
            s = string_.ReadHermite(delay);
        }
    }
    else
    {
        delay *= 1.0f - curved_bridge_ * bridge_curving_;
        s = string_.ReadHermite(delay);

        const float value = fabsf(s) - 0.025f;
        const float sign  = s > 0.0f ? 1.0f : -1.5f;
        curved_bridge_    = (fabsf(value) + value) * sign;
    }

    s += in;
    s = fclamp(s, -20.f, +20.f);

    s = dc_blocker_.Process(s);
    s = iir_damping_filter_.Process(s);
    string_.Write(s);
    return s;
}

float String::Process(const float in)
{
    if(dirty_)
        Update();

    const bool curved = non_linearity_amount_ <= 0.0f;
    if(src_ratio_ >= 1.0f)
    {
        // Above 11.7 Hz: one step of the string per sample.
        src_phase_     = 1.0f;
        out_sample_[1] = out_sample_[0];
        out_sample_[0] = curved
                             ? ProcessInternal<NON_LINEARITY_CURVED_BRIDGE>(in)
                             : ProcessInternal<NON_LINEARITY_DISPERSION>(in);
        return out_sample_[0];
    }

    // If there is not enough delay time in the delay line, we play at the
    // lowest possible note and we upsample on the fly with a shitty linear
    // interpolator. We don't care because it's a corner case (frequency_ < 11.7Hz)
    src_phase_ += src_ratio_;
    if(src_phase_ > 1.0f)
    {
        src_phase_ -= 1.0f;
        const float s = curved
                            ? ProcessInternal<NON_LINEARITY_CURVED_BRIDGE>(in)
                            : ProcessInternal<NON_LINEARITY_DISPERSION>(in);
        out_sample_[1] = out_sample_[0];
        out_sample_[0] = s;
    }
    return out_sample_[1] * (1.0f - src_phase_) + out_sample_[0] * src_phase_;
}
