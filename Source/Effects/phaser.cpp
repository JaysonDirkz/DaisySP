#include "dsp.h"
#include "phaser.h"
#include <math.h>

using namespace daisysp;

//PhaserEngine stuff
void PhaserEngine::Init(float sample_rate)
{
    sample_rate_ = sample_rate;

    del_.Init();
    lfo_freq_ = 0.f;
    lfo_amp_  = 0.f;
    feedback_ = .2f;
    SetFreq(200.f);

    del_.SetDelay(0.f);

    os_ = 30.f; //30 hertz frequency offset, lower than this introduces crunch
    deltime_ = 0.f;

    last_sample_ = 0.f;
    lfo_phase_   = 0.f;
    SetLfoFreq(.3);
    SetLfoDepth(.9);
}

float PhaserEngine::Process(float in)
{
    float lfo_sig = ProcessLfo();
    fonepole(deltime_, sample_rate_ / (lfo_sig + ap_freq_ + os_), .0001f);

    last_sample_ = del_.Allpass(in + feedback_ * last_sample_, deltime_, .3f);

    return (in + last_sample_) * .5f; //equal mix
}

void PhaserEngine::SetLfoDepth(float depth)
{
    lfo_amp_ = fclamp(depth, 0.f, 1.f);
}

void PhaserEngine::SetLfoFreq(float lfo_freq)
{
    lfo_freq = 4.f * lfo_freq / sample_rate_;
    lfo_freq *= lfo_freq_ < 0.f ? -1.f : 1.f; //if we're headed down, keep going
    lfo_freq_ = fclamp(lfo_freq, -.25f, .25f); //clip at +/- .125 * sr
}

void PhaserEngine::SetFreq(float ap_freq)
{
    ap_freq_ = fclamp(ap_freq, 0.f, 20000.f); //0 - 20kHz
}

void PhaserEngine::SetFeedback(float feedback)
{
    feedback_ = fclamp(feedback, 0.f, .75f);
}

float PhaserEngine::ProcessLfo()
{
    lfo_phase_ += lfo_freq_;

    //wrap around and flip direction
    if(lfo_phase_ > 1.f)
    {
        lfo_phase_ = 1.f - (lfo_phase_ - 1.f);
        lfo_freq_ *= -1.f;
    }
    else if(lfo_phase_ < -1.f)
    {
        lfo_phase_ = -1.f - (lfo_phase_ + 1.f);
        lfo_freq_ *= -1.f;
    }

    return lfo_phase_ * lfo_amp_ * ap_freq_;
}

//Phaser Stuff
void Phaser::Init(float sample_rate)
{
    for(size_t i = 0; i < kMaxPoles; i++)
    {
        engines_[i].Init(sample_rate);
    }

    for(int i = 0; i < kMaxPoles; i++)
    {
        starts_[i] = i == 0;
    }
    ran_           = false;
    poles_changed_ = true;
    poles_         = 4;
    gain_frac_ = .5f;
}

float Phaser::Process(float in)
{
    if(poles_changed_)
    {
        // Engines from here on stop, the ones before go on: they are no longer equal.
        poles_changed_ = false;
        if(poles_ < kMaxPoles && !starts_[poles_])
        {
            int first = poles_;
            while(!starts_[first])
                --first;
            if(ran_)
                engines_[poles_] = engines_[first];
            starts_[poles_] = true;
        }
    }
    ran_ = true;

    float sig = 0.f;
    for(int i = 0; i < poles_;)
    {
        int next = i + 1;
        while(next < poles_ && !starts_[next])
            ++next;
        sig += engines_[i].Process(in) * static_cast<float>(next - i);
        i = next;
    }
    return sig;
}

void Phaser::SetPoles(int poles)
{
    poles = DSY_CLAMP(poles, 1, 8);
    if(poles != poles_)
    {
        poles_         = poles;
        poles_changed_ = true;
    }
}

void Phaser::SetLfoDepth(float depth)
{
    for(int i = 0; i < kMaxPoles; i++)
        if(starts_[i] || !ran_)
            engines_[i].SetLfoDepth(depth);
}

void Phaser::SetLfoFreq(float lfo_freq)
{
    for(int i = 0; i < kMaxPoles; i++)
        if(starts_[i] || !ran_)
            engines_[i].SetLfoFreq(lfo_freq);
}

void Phaser::SetFreq(float ap_freq)
{
    for(int i = 0; i < kMaxPoles; i++)
        if(starts_[i] || !ran_)
            engines_[i].SetFreq(ap_freq);
}

void Phaser::SetFeedback(float feedback)
{
    for(int i = 0; i < kMaxPoles; i++)
        if(starts_[i] || !ran_)
            engines_[i].SetFeedback(feedback);
}
