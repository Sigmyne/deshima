package com.sigmyne.deshima;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.StringTokenizer;

import jnum.Constant;
import jnum.ExtraMath;
import jnum.Unit;
import jnum.Util;
import jnum.data.DataPoint;
import jnum.data.Statistics;
import jnum.data.WindowFunction;
import jnum.data.fitting.ChiSquared;
import jnum.data.fitting.DownhillSimplex;
import jnum.data.fitting.Minimizer;
import jnum.data.fitting.Parameter;
import jnum.fft.FloatFFT;

class SourceSpectrum implements Cloneable {
    ArrayList<Bin> bins = new ArrayList<>();

    private double weightScale = 1.0;

    @Override
    protected SourceSpectrum clone() {
        try {
            return (SourceSpectrum) super.clone();
        }
        catch(CloneNotSupportedException e) {
            return null;
        }
    }

    public SourceSpectrum copy() {
        SourceSpectrum copy = clone();
        copy.bins = new ArrayList<>(bins.size());
        for(Bin bin : bins) copy.bins.add(bin.clone());
        return copy;
    }

    public Bin getBin(double frequency) {
        double mind = Double.POSITIVE_INFINITY;
        Bin nearest = null;

        for(Bin bin : bins) {
            double d = Math.abs(bin.frequency - frequency);
            if(d < 0.001 * bin.frequency && d < mind) {
                mind = d;
                nearest = bin;
            }
        }
        return nearest;
    }

    private void addBin(double fGHz, double fraction) {
        Bin bin = getBin(fGHz);
        if(bin == null) {
            bin = new Bin();
            bin.frequency = fGHz;
            bin.coupling = fraction;
            bins.add(bin);
        }
    }

    public void addBin(DeshimaChannel channel) { addBin(channel.frequency, 1.0); }

    public void reset() { for(Bin c : bins) c.reset(); }

    public void addAliasedBins(DeshimaBandpass bandpass) {
        ArrayList<Bin> base = new ArrayList<>(bins);
        for(Bin bin : base) if(4.0 * bandpass.valueAt(2.0 * bin.frequency) > harmonicFluxFraction) addAlias(bin);
    }

    public void removeAliasedBins(DeshimaBandpass bandpass) {
        ArrayList<Bin> base = new ArrayList<>(bins);
        for(Bin bin : base) if(4.0 * bandpass.valueAt(2.0 * bin.frequency) > harmonicFluxFraction) bins.remove(bin);
    }

    private void addAlias(Bin bin) {
        double bp1 = DeshimaData.bandpass.valueAt(bin.frequency);
        double bp2 = 4.0 * DeshimaData.bandpass.valueAt(2.0 * bin.frequency); // flux goes as f^2 (black body)
        double f = bp1 / (bp1 + bp2);

        bin.coupling = f;
        addBin(2.0 * bin.frequency, 1.0 - f);
    }

    public void write(String filename) throws IOException {
        for(Bin bin : bins) {
            if(DeshimaData.bandpass.valueAt(2.0 * bin.frequency) > harmonicFluxFraction) {
                SourceSpectrum.Bin bin2 = getBin(2.0 * bin.frequency);

                // Duplicate data into harmonic bin
                bin2.flux = bin.flux;
                bin2.weight = bin.weight;
                bin2.time = bin.time;
            }
        }

        try(PrintWriter out = new PrintWriter(new FileOutputStream(filename))) {
            Bin[] values = new Bin[bins.size()];
            bins.toArray(values);
            Arrays.sort(values);

            for(Bin c : values) {
                out.println(Util.f5.format(c.frequency) + "\t" + Util.e5.format(c.flux) + "\t"
                        + Util.e5.format(c.weight > 0.0 ? Math.sqrt(1.0 / c.weight) : Double.NaN) + "\t" + Util.e5.format(c.time) + "\t"
                        + Util.f5.format(c.coupling));
            }
        }

        System.err.println("Written " + filename);
    }

    public void read(String filename) throws IOException {
        bins.clear();

        try(BufferedReader in = new BufferedReader(new InputStreamReader(new FileInputStream(filename)))) {
            String line = null;
            while((line = in.readLine()) != null) {
                StringTokenizer tokens = new StringTokenizer(line);
                if(tokens.countTokens() < 4) continue;

                Bin bin = new Bin();
                bin.frequency = Double.parseDouble(tokens.nextToken());
                bin.flux = Double.parseDouble(tokens.nextToken());
                double rms = Double.parseDouble(tokens.nextToken());
                bin.weight = Double.isNaN(rms) ? 0.0 : 1.0 / (rms * rms);
                bin.time = Double.parseDouble(tokens.nextToken());

                bins.add(bin);
            }
        }
    }

    public void norm() { for(Bin c : bins) c.flux /= c.weight; }

    public void addBase() {
        for(Bin c : bins) {
            c.flux += c.base;
            c.base = 0.0;
        }
    }

    public void add(final SourceSpectrum s) {
        for(Bin from : s.bins) {
            Bin to = getBin(from.frequency);
            if(to == null) bins.add(from);
            else {
                to.flux = from.weight * from.flux + to.weight * to.flux;
                to.weight += from.weight;
                to.time += from.time;
                to.flux /= to.weight;
            }
        }
    }

    /**
     * A sigle bin in the frequency spectrum.
     * 
     * @author Attila Kovacs
     */
    public static class Bin implements Comparable<Bin>, Cloneable {
        double frequency;
        double flux;
        double weight;
        double time;
        double base;
        double coupling; // Fraction of degenerate black-body flux carried in this bin vs some other bin.

        @Override
        public Bin clone() {
            try {
                return (Bin) super.clone();
            }
            catch(CloneNotSupportedException e) {
                return null;
            }
        }

        void reset() {
            base = flux;
            flux = 0.0;
            weight = 0.0;
            time = 0.0;
        }

        @Override
        public int compareTo(Bin c) {
            if(Math.abs(c.frequency - frequency) < 1e-3) return 0;
            return frequency < c.frequency ? -1 : 1;
        }

        public double rms() { return 1.0 / Math.sqrt(weight); }

        public double s2n() { return flux * Math.sqrt(weight); }

        public boolean isValid() { return weight > 0.0 && !Double.isNaN(flux); }
    }

    public void smooth(double R) {
        ArrayList<Bin> list = new ArrayList<>();

        for(Bin bin : bins) {
            double sum = 0.0, sumt = 0.0, sumw = 0.0;

            for(Bin bin2 : bins) if(Math.abs(bin.frequency - bin2.frequency) < 3.0 * bin.frequency / R) {
                double dev = (bin.frequency - bin2.frequency) / bin.frequency * R * Constant.sigmasInFWHM;
                double g = Math.exp(-0.5 * dev * dev);
                sum += bin2.weight * g * bin2.flux;
                sumt += bin2.weight * bin2.time;
                sumw += bin2.weight * g * g;
            }

            if(sumw > 0.0) {
                Bin smoothed = bin.clone();
                smoothed.flux = sum / sumw;
                smoothed.time = sumt / sumw;
                smoothed.weight = sumw;
                list.add(smoothed);
            }
        }

        bins.clear();
        bins.addAll(list);
    }

    public void kill(double fromf, double tof) {
        for(Bin bin : bins) if(bin.frequency >= fromf && bin.frequency < tof) {
            bin.flux = Double.NaN;
            bin.weight = 0.0;
        }
    }

    public int countValid() {
        int n = 0;
        for(Bin bin : bins) if(bin.isValid()) n++;
        return n;
    }

    public double getChi2() {
        double sum = 0.0;
        int n = 0;
        for(Bin bin : bins) if(bin.isValid()) {
            sum += bin.weight * bin.flux * bin.flux;
            n++;
        }
        return sum / n;
    }

    public double getRobustDiffChi2() {
        double[] chi2 = new double[bins.size()];
        int n = 0;

        DataPoint last = null;
        for(Bin bin : bins) if(bin.isValid()) {
            DataPoint p = new DataPoint(bin.flux, bin.rms());

            if(last != null) {
                last.subtract(p);
                double d = last.significance();
                chi2[n++] = d * d;
            }

            last = p;
        }

        return Statistics.median(chi2, 0, n) / (2.0 * Statistics.medianNormalizedVariance);
    }

    public double getRobustChi2() {
        double[] chi2 = new double[bins.size()];
        int n = 0;

        for(Bin bin : bins) if(bin.isValid()) chi2[n++] = bin.weight * bin.flux * bin.flux;

        return Statistics.median(chi2, 0, n) / Statistics.medianNormalizedVariance;
    }

    public void scaleWeights(double factor) {
        for(Bin bin : bins) bin.weight *= factor;
        weightScale *= factor;
    }

    public double getWeightScale() { return weightScale; }

    public Continuum fitContinuum(int order) {
        Continuum c = new Continuum();
        if(order > 1) c.fitQuadratic();
        else c.fitLinear();
        return c;
    }

    public void notchFilter(double l, double bw) {
        Bin[] sorted = new Bin[bins.size()];
        bins.toArray(sorted);
        Arrays.sort(sorted);

        for(int from = 0; from < sorted.length;) {
            double tof = sorted[from].frequency + bw;
            double A = 0.0, B = 0.0, sumw = 0.0;
            int to;

            for(to = from; to < sorted.length; to++) {
                Bin bin = sorted[to];

                if(!bin.isValid()) continue;
                if(bin.s2n() > 5.0) continue;
                if(bin.frequency >= tof) break;

                double phi = Constant.twoPi * bin.frequency * Unit.GHz * l / Constant.c;
                A += bin.weight * Math.sin(phi) * bin.flux;
                B += bin.weight * Math.cos(phi) * bin.flux;
                sumw += bin.weight;
            }

            System.err.println("### notch " + from + " -- " + to);

            if(sumw > 0.0) {
                A *= 2.0 / sumw;
                B *= 2.0 / sumw;
                for(int i = from; i < to; i++) {
                    Bin bin = sorted[i];
                    double phi = Constant.twoPi * bin.frequency * Unit.GHz * l / Constant.c;
                    bin.flux -= A * Math.sin(phi) + B * Math.cos(phi);
                }
            }

            from = to;
        }
    }

    public void writeFFT(String fileName) throws IOException {
        double fromf = Double.POSITIVE_INFINITY;
        double tof = 0.0;
        int n = 0;
        for(Bin bin : bins) if(bin.isValid() && bin.coupling > 0.9) {
            if(bin.frequency < fromf) fromf = bin.frequency;
            if(bin.frequency > tof) tof = bin.frequency;
            n++;
        }

        writeFFT(fileName, fromf, tof, ExtraMath.pow2ceil(n));
    }

    public void writeFFT(String fileName, double fromf, double tof, int channels) throws IOException {
        SourceSpectrum flattened = fitContinuum(1).remove();

        float[] spec = new float[channels];
        double df = (tof - fromf) / channels;

        for(Bin bin : flattened.bins) if(bin.isValid()) if(bin.frequency >= fromf && bin.frequency < tof) {
            int c = (int) Math.floor((bin.frequency - fromf) / df);
            spec[c] += (float) (bin.weight * bin.flux);
        }

        int coarse = 1;
        double P[] = new FloatFFT().averagePower(spec, WindowFunction.getBoxcar(channels / coarse));
        double dl = coarse * Constant.c / (tof - fromf) / Unit.GHz;

        try(PrintWriter out = new PrintWriter(new FileOutputStream(fileName))) {
            for(int c = 0; c < P.length; c++) {
                out.println(Util.f5.format(c * dl) + "\t" + Util.e5.format(P[c]));
            }
        }

        System.err.println("Written " + fileName);
    }

    public DataPoint mean() {
        double sum = 0.0, sumw = 0.0;
        for(Bin bin : bins) if(bin.isValid()) {
            sum += bin.weight * bin.flux;
            sumw += bin.weight;
        }
        return new DataPoint(sum / sumw, Math.sqrt(1.0 / sumw));
    }

    public double min() {
        double min = Double.POSITIVE_INFINITY;
        for(Bin bin : bins) if(bin.flux < min) min = bin.flux;
        return min;
    }

    public double max() {
        double max = Double.NEGATIVE_INFINITY;
        for(Bin bin : bins) if(bin.flux > max) max = bin.flux;
        return max;
    }

    /**
     * A quadratic (or linear) model of the in-band continuum spectrum.
     * 
     * @author Attila Kovacs
     *
     */
    public class Continuum {
        public Parameter a = new Parameter("a", 0.0), b = new Parameter("b", 0.0), c = new Parameter("c", 0.0);
        public double beta = 1.5;

        public double valueAt(double freq) {
            freq -= 300.0;
            return (a.value() * freq + b.value()) * freq + c.value();
        }

        public double getChi2() {
            double chi2 = 0.0;

            // Use only the bins that have no significant aliasing
            for(Bin bin : bins) if(bin.isValid() && bin.coupling > 0.95) {
                double dev = bin.flux - valueAt(bin.frequency);
                chi2 += bin.weight * dev * dev;
            }
            return chi2;
        }

        public void fitQuadratic() {
            a.setValue((max() - min()) / 1e4);
            b.setValue((max() - min()) / 100.0);
            c.setValue(mean().value());

            ChiSquared chi2 = new ChiSquared() {
                @Override
                public Double evaluate() { return getChi2(); }
            };

            Minimizer minimizer = new DownhillSimplex(chi2, new Parameter[] { a, b, c });

            try {
                minimizer.minimize();
                // System.err.println(a.toString() + ", " + b.toString() + ", " + c.toString());
            }
            catch(Exception e) {}
        }

        public void fitLinear() {
            a.setValue(0.0);
            b.setValue((max() - min()) / 100.0);
            c.setValue(mean().value());

            ChiSquared chi2 = new ChiSquared() {
                @Override
                public Double evaluate() { return getChi2(); }
            };

            Minimizer minimizer = new DownhillSimplex(chi2, new Parameter[] { b, c });

            try {
                minimizer.minimize();
                // System.err.println(b.toString() + ", " + c.toString());
            }
            catch(Exception e) {}
        }

        SourceSpectrum remove() {
            SourceSpectrum s = new SourceSpectrum();
            for(Bin bin : bins) {
                Bin flat = bin.clone();
                flat.flux -= valueAt(bin.frequency);
                s.bins.add(flat);
            }
            return s;
        }
    }

    /**
     * The minimum fraction of flux that ends up in a harmonic channel (at 2 times the fundamental frequency), taking into account the bandpass (lowpass) filter
     * response, and assuming a blackbody spectrum with kT >> hf (i.e. Rayleigh-Jeans spectrum with S(f) ~ f ** 2).
     * 
     */
    public static double harmonicFluxFraction = 0.2;
}
