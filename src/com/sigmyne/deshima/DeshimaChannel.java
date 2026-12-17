package com.sigmyne.deshima;

import java.util.Collection;
import java.util.List;

import com.sigmyne.deshima.DeshimaData.Signal;

/**
 * A DESHIMA detector channel, and its properties.
 * 
 * @author Attila Kovacs
 *
 */
public class DeshimaChannel implements Cloneable, Comparable<DeshimaChannel> {
    boolean isValid = true;
    double frequency;
    double weight = 1.0;
    double level = 0.0;
    int nDrifts = 0;
    double[] chopWaveform;
    int idx;
    int chipSide;
    int flags;

    /** KID response coefficient */
    float p0;

    /** [K] KID response T0 temeprarure offset parameter from room temperature (289 K) */
    float T0;

    /** Forward efficiency */
    float eta_f;

    /** Sky emissivity in the [0:1] range. */
    float eps; // TODO calculate from APEX PWV and atm model

    float Q;
    float lineCoupling = 1.0F;

    @Override
    public DeshimaChannel clone() {
        try {
            return (DeshimaChannel) super.clone();
        }
        catch(CloneNotSupportedException e) {
            return null;
        }
    }

    @Override
    public int compareTo(DeshimaChannel c) {
        if(this == c) return 0;
        if(frequency == c.frequency) return 0;
        return frequency < c.frequency ? -1 : 1;
    }

    void flagGain(Signal s, double min, double max) { if(s.gain[idx] < min || s.gain[idx] > max) isValid = false; }

    void level(List<DeshimaFrame> frames) {
        double sum = 0.0;
        double sumw = 0.0;

        for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
            sum += frame.weight * frame.data[idx];
            sumw += frame.weight;
        }

        if(sumw > 0.0) {
            double dLevel = sum / sumw;
            level += dLevel;
            for(DeshimaFrame f : frames) f.data[idx] -= dLevel;
        }
    }

    private void levelChop(List<DeshimaFrame> frames, int from, int to) {
        double sumA = 0.0, sumB = 0.0, sumwA = 0.0, sumwB = 0.0;

        // Calculate the mean level for A and B separately
        for(int t = from; t < to; t++) {
            DeshimaFrame frame = frames.get(t);
            if(frame.isValid && frame.dataFlag[idx] == 0) {
                if(frame.chop > 0) {
                    sumA += frame.weight * frame.data[idx];
                    sumwA += frame.weight;
                }
                else if(frame.chop < 0) {
                    sumB += frame.weight * frame.data[idx];
                    sumwB += frame.weight;
                }
            }
        }

        if(sumwA > 0.0 && sumwB > 0.0) {
            // Level to the mean between <A> a </B>
            double drift = 0.5 * (sumA / sumwA + sumB / sumwB);
            for(int t = from; t < to; t++) frames.get(t).data[idx] -= drift;
        }
        else {
            for(int t = from; t < to; t++) frames.get(t).isValid = false;
        }
    }

    void levelChops(List<DeshimaFrame> frames, int cycles) {
        nDrifts = 0;
        int from = 0;

        for(; from < frames.size(); from++) {
            DeshimaFrame frame = frames.get(from);
            if(frame.chopCycleStart >= 0) break;
            frame.isValid = false;
        }

        while(from < frames.size()) {
            // Find end of chop cycle
            int to;
            for(to = from + 1; to < frames.size(); to++) {
                DeshimaFrame frame = frames.get(to);
                if(frame.chopCycleStart >= 0 && frame.chopCycleStart % cycles == 0) break;
            }

            levelChop(frames, from, to);
            from = to;
            nDrifts++;
        }
    }

    void chopWaveform(List<DeshimaFrame> frames, int cycles, int samples) {
        if(chopWaveform == null || samples != chopWaveform.length) chopWaveform = new double[samples];

        double[] dw = new double[samples], sumw = new double[samples];

        int lastChop = -1;

        for(int t = 0; t < frames.size(); t++) {
            DeshimaFrame frame = frames.get(t);
            if(frame.chopCycleStart > 0 && frame.chopCycleStart % cycles == 0) lastChop = t;
            if(lastChop < 0) continue;

            int i = t - lastChop;
            if(frame.isValid && frame.dataFlag[idx] == 0 && i < samples) {
                dw[i] += frame.weight * frame.data[idx];
                sumw[i] += frame.weight;
            }
        }

        for(int i = 0; i < samples; i++) if(sumw[i] > 0.0) {
            dw[i] /= sumw[i];
            chopWaveform[i] += dw[i];
        }

        lastChop = -1;
        for(int t = 0; t < frames.size(); t++) {
            DeshimaFrame frame = frames.get(t);
            if(frame.chopCycleStart > 0 && frame.chopCycleStart % cycles == 0) lastChop = t;
            if(lastChop < 0) continue;

            int i = t - lastChop;
            if(i < samples) frames.get(t).data[idx] -= dw[i];
        }
    }

    void solveGains(Signal signal, List<DeshimaFrame> frames) {
        if(signal == null) return;

        double sum = 0.0, sumw = 0.0;

        for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
            double C = signal.value[frame.idx];
            double wC = frame.weight * C;
            sum += wC * frame.data[idx];
            sumw += wC * C;
        }

        if(sumw <= 0.0) return;

        double dG = sum / sumw;

        for(DeshimaFrame frame : frames) {
            frame.data[idx] -= dG * signal.value[frame.idx];

            // FIXME accumulate over all frames in thread-safe way
            // signal.frameDep[frame.idx] = (float) (frame.weight * C * C / sumw);
        }

        signal.gain[idx] += (float) dG;
        signal.solvedGains[idx] = true;
    }

    void solveNonlinearity(Signal signal, List<DeshimaFrame> frames) {
        if(signal == null) return;

        double sum = 0.0, sumw = 0.0;

        for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
            double C = signal.value[frame.idx];
            double C2 = C * C;
            double wC2 = frame.weight * C2;
            sum += wC2 * frame.data[idx];
            sumw += wC2 * C2;
        }

        if(sumw <= 0.0) return;

        double dNL = sum / sumw;

        for(DeshimaFrame frame : frames) {
            double C = signal.value[frame.idx];
            frame.data[idx] -= dNL * C * C;
            // FIXME accumulate over all frames in thread-safe way
            // signal.nlFrameDep[frame.idx] = (float) (frame.weight / sumw);
        }

        signal.nonlinear[idx] += (float) dNL;
        signal.solvedNL[idx] = true;
    }

    void notchFilter(List<DeshimaFrame> frames, int windowSize) {
        double omega0 = 2.0 * Math.PI * (8.15 / 4.0);

        for(int from = 0; from < frames.size(); from += windowSize) {
            int to = Math.min(from + windowSize, frames.size());
            double sumw = 0.0;

            double[] A = new double[4], B = new double[4];

            for(int t = from; t < to; t++) {
                DeshimaFrame frame = frames.get(t);
                if(frame.isValid && frame.dataFlag[idx] == 0) {
                    double x = frame.data[idx];
                    double phi0 = omega0 * frame.time;
                    for(int k = 0; k < A.length; k++) {
                        A[k] += frame.weight * x * Math.sin((k + 1) * phi0);
                        B[k] += frame.weight * x * Math.cos((k + 1) * phi0);
                        sumw += frame.weight;
                    }
                }
            }
            if(sumw > 0) {
                for(int k = 0; k < A.length; k++) {
                    A[k] *= 2.0 / sumw;
                    B[k] *= 2.0 / sumw;
                }

                for(int t = from; t < to; t++) {
                    DeshimaFrame frame = frames.get(t);
                    double phi0 = omega0 * frame.time;

                    for(int k = 0; k < A.length; k++) {
                        frame.data[idx] -= A[k] * Math.sin((k + 1) * phi0);
                        frame.data[idx] -= B[k] * Math.cos((k + 1) * phi0);
                    }
                }
            }
        }
    }

    void calcWeight(List<DeshimaFrame> frames, Collection<Signal> signals) {
        double sum = 0.0, sumfw = 0.0;
        for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
            sum += frame.weight * frame.data[idx] * frame.data[idx];
            sumfw += frame.weight;
        }

        sumfw -= nDrifts;
        for(Signal s : signals) sumfw -= s.channelDep[idx];

        if(chopWaveform != null) for(int i = 0; i < chopWaveform.length; i++) if(chopWaveform[i] != 0.0) sumfw -= 1.0;

        weight = sumfw > 0.0 ? sumfw / sum : 0.0;
    }

    double sourceGain(DeshimaFrame f, Signal sky) {
        // deviation from median on the chop waveform is +/- half the source flux
        // atmospheric transparency is (1 - eps)
        double g = 0.5 * (1.0 - eps);

        // Modulate with chop / nod
        if(f.chop < 0) g = -g;
        if(f.nod < 0) g = -g;

        if(sky == null) return g;

        // sky signal gives differential transparency variation around the mean.
        return g * (1.0 - sky.gain[idx] * sky.value[f.idx] / f.Tamb / (1.0 - eps));
    }

    void accumulateSource(List<DeshimaFrame> frames, Signal sky, SourceSpectrum s, double samplingInterval) {
        if(!isValid) return;

        SourceSpectrum.Bin bin = s.getBin(frequency);

        for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
            double g = sourceGain(frame, sky);
            double wg = weight * frame.weight * g;
            bin.flux += wg * frame.data[idx];
            bin.weight += wg * g;
            bin.time += samplingInterval;
        }
    }

    void syncSource(List<DeshimaFrame> frames, Signal sky, SourceSpectrum s, double samplingInterval) {
        if(!isValid) return;

        SourceSpectrum.Bin bin = s.getBin(frequency);

        for(DeshimaFrame frame : frames) frame.data[idx] -= sourceGain(frame, sky) * bin.flux;
    }
}
