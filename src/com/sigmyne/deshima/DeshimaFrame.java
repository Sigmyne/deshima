package com.sigmyne.deshima;

import java.util.Collection;
import java.util.List;
import java.util.StringTokenizer;

import com.sigmyne.deshima.DeshimaData.Signal;

import jnum.astro.HorizontalCoordinates;

/**
 * A frame holds the set of set of samples from the detector readout data at a single time / instant.
 * 
 * @author Attila Kovacs
 */
public class DeshimaFrame {
    /** 0-based index in time series */
    int idx;

    /** [s] Timestamp (absolute or relative) */
    double time;

    /** [day] Modified Julian Date (TT-based) */
    double mjd;

    /** Whether the frame contains valid and usable data. Frames that are not 'valid' should not be used. */
    boolean isValid = true;

    /** +1 or -1, indicating the chop direction, or else 0 if not chopping / nodding */
    int chop = 0;

    /** +1 or -1, indicating the nod direction, or else 0 if not chopping / nodding */
    int nod = 0;

    /** Azimuth / elevation */
    HorizontalCoordinates horizontal;

    /** [mm] Precipitable Water Vapor from the APEX radiometer */
    float apexPWV;

    /** [mm] Inferred Precipitable Water Vapor level */
    float pwv;

    /** [K] Ambient temperature */
    float Tamb = 280.0F;

    /** [K] Cabin temperature */
    float Tcabin = 290.0F;

    /** [K] ADR temperature */
    float Tadr;

    /** [Pa] atmospheric pressure */
    float pressure;

    /** [1] Humidity fraction */
    float humidity;

    /**
     * Marker for the starting frame of a chop cycle. It is 0 if the frame is not at the start of the chop cycle, otherwise it carries the serial number of the
     * chop cycle from the beginning of the data file.
     */
    int chopCycleStart = -1;

    /** channel data, ordered by <code>Channel.idx</code> */
    float[] data;

    /** Data flags, ordered by <code>Channel.idx</code>. Generally only data with flag = 0, should be used */
    byte[] dataFlag;

    /** Relative weight, usually derived via 1/&chi;<sub>r</sub><sup>2</sup>. */
    double weight = 1.0;

    /** Number of spikes removed by the de-spiking step */
    int spikes;

    void read(String line, List<DeshimaChannel> channels) throws IllegalStateException {
        StringTokenizer tokens = new StringTokenizer(line, " \t\r,");

        if(!tokens.hasMoreTokens()) throw new IllegalStateException("empty line");

        time = Double.parseDouble(tokens.nextToken());

        if(!tokens.hasMoreTokens()) throw new IllegalStateException("invalid time");
        String state = tokens.nextToken();
        if(state.equalsIgnoreCase("alpha")) nod = 1;
        else if(state.equalsIgnoreCase("beta")) nod = -1;
        else isValid = false;

        if(!tokens.hasMoreTokens()) throw new IllegalStateException("no phase column");
        String phase = tokens.nextToken();
        if(phase.equalsIgnoreCase("A")) chop = 1;
        else if(phase.equalsIgnoreCase("B")) chop = -1;
        else isValid = false;

        data = new float[channels.size()];
        dataFlag = new byte[channels.size()];

        for(int c = 0; c < channels.size(); c++) {
            if(tokens.hasMoreTokens()) data[c] = Float.parseFloat(tokens.nextToken());
            else dataFlag[c] |= FLAG_AWOL;

            if(Double.isNaN(data[c])) {
                data[c] = 0.0F;
                dataFlag[c] |= FLAG_AWOL;
            }
        }

        if(!isValid) weight = 0.0;
    }

    void decorrelate(Signal signal) { decorrelate(signal, null); }

    void decorrelate(Signal signal, List<DeshimaChannel> removeFromChannels) {
        if(!isValid) return;

        double sum = 0.0, sumw = 0.0;

        for(DeshimaChannel channel : signal.selection) if(channel.isValid && dataFlag[channel.idx] == 0) {
            double G = signal.gain[channel.idx];
            double wG = channel.weight * G;
            sum += wG * data[channel.idx];
            sumw += wG * G;
        }

        if(sumw <= 0.0) return;

        double dC = sum / sumw;

        if(removeFromChannels == null) removeFromChannels = signal.selection;
        for(DeshimaChannel channel : removeFromChannels) {
            data[channel.idx] -= signal.gain[channel.idx] * dC + signal.nonlinear[channel.idx] * (2.0 * signal.value[idx] + dC) * dC;
            // FIXME accumulate over all frames in thread safe way...
            // signal.channelDep[channel.idx] = (float) (channel.weight / sumw);
        }

        signal.solvedSignal[idx] = true;
        signal.value[idx] += (float) dC;
        signal.weight[idx] = (float) sumw;
    }

    void calcWeight(List<DeshimaChannel> channels, Collection<Signal> signals) {
        if(!isValid) weight = 0.0;
        else {
            double chi2 = 0.0;
            int n = 0;
            for(DeshimaChannel channel : channels) if(channel.isValid && dataFlag[channel.idx] == 0) {
                chi2 += channel.weight * data[channel.idx] * data[channel.idx];
                n++;
            }

            for(Signal signal : signals) n -= signal.frameDep[idx] + signal.nlFrameDep[idx];

            weight = n > 1 ? (n - 1) / chi2 : 0.0;
            if(weight > 1.0) weight = 1.0;
        }
    }

    void despike(List<DeshimaChannel> channels, double level) {
        if(!isValid) return;

        double L2 = level * level;
        spikes = 0;

        for(DeshimaChannel channel : channels) {
            dataFlag[channel.idx] &= ~FLAG_SPIKE;
            if(dataFlag[channel.idx] == 0 && (data[channel.idx] * data[channel.idx] * weight * channel.weight) > L2) {
                dataFlag[channel.idx] |= FLAG_SPIKE;
                spikes++;
            }
        }
    }

    /** Sample flag (for <code>Frame.flag</code>) indicating missing or invalid data */
    public static byte FLAG_AWOL = 1;

    /** Sample flag (for <code>Frame.flag</code>) indicating a sample that was flagged as a spike */
    public static byte FLAG_SPIKE = 2;

    /** Sample flag (for <code>Frame.flag</code>) indicating a sample that was temporarily flagged by the user */
    public static byte FLAG_USER = 8;
}
