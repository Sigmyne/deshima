package com.sigmyne.deshima;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.StringTokenizer;

import jnum.math.Range;

public class SourceCombiner {

    public static void usage() {
        PrintStream out = System.out;
        out.println("combine -- Combine DESHIMA source spectra (by Attila Kovacs)\n");
        out.println("Syntax: combine [OPTIONS] source-spectrum [[OPTION] source-spectrum ...]");
        out.println("Options:");
        out.println("   -weight              Noise weight input spectra before co-adding.");
        out.println("   -despike=<S/N>       Despike bins, input by input, above the specified threshold.");
        out.println("   -smooth=<R>          Smooth output spectra by a Gaussian with resolution <R>.");
        out.println("   -kill=<from-to>      Discard data in bins within the specified frequency range (GHz).");
        out.println("   -notch=<l>           Notch filter for cavities of length l (m).");
        out.println("   -out=<filename>      Output filename for source (default: 'combined.dat').");
        out.println("   -fft=<filename>      Write FFT of spectrum to specified filename.");
        out.println();
        System.exit(0);
    }

    public static void main(String[] args) throws Exception {
        SourceSpectrum combined = new SourceSpectrum();
        ArrayList<SourceSpectrum> components = new ArrayList<>();

        String outName = "combined.dat";
        double smoothR = Double.NaN;
        ArrayList<Range> killRanges = new ArrayList<>();
        ArrayList<Double> notchFilters = new ArrayList<>();
        boolean noiseWeight = false;
        String fftFile = null;
        double spikeLevel = Double.NaN;

        if(args.length < 1) usage();

        for(String arg : args) {
            if(arg.charAt(0) == '-') {
                StringTokenizer option = new StringTokenizer(arg.substring(1), "=: \t");
                String key = option.nextToken();

                if(key.equals("smooth")) smoothR = Double.parseDouble(option.nextToken());
                else if(key.equals("weight")) noiseWeight = true;
                else if(key.equals("fft")) fftFile = option.nextToken();
                else if(key.equals("despike")) spikeLevel = Double.parseDouble(option.nextToken());
                else if(key.equals("kill")) {
                    Range r = new Range();
                    r.parse(option.nextToken(), true);
                    killRanges.add(r);
                }
                else if(key.equals("notch")) notchFilters.add(Double.parseDouble(option.nextToken()));
                else if(key.equals("out")) outName = option.nextToken();
                else if(key.equals("help")) usage();
                else System.err.println("Unknown option '" + key + "'");
            }
            else {
                SourceSpectrum source = new SourceSpectrum();
                source.read(arg);
                if(noiseWeight) source.scaleWeights(1.0 / source.getRobustDiffChi2());
                combined.add(source);
                components.add(source);
            }
        }

        if(spikeLevel > 0.0) {
            SourceSpectrum despiked = new SourceSpectrum();
            double l2 = spikeLevel * spikeLevel;
            int n = 0;

            for(SourceSpectrum s : components) {
                for(SourceSpectrum.Bin b : s.bins) {
                    double dev = b.flux - combined.getBin(b.frequency).flux;
                    if(b.weight * dev * dev > l2) {
                        b.weight = 0.0;
                        b.time = 0.0;
                        n++;
                    }
                }
                despiked.add(s);
            }

            System.err.println("Spikes removed: " + n);
            combined = despiked;
        }

        for(Range r : killRanges) combined.kill(r.min(), r.max());
        for(Double l : notchFilters) combined.notchFilter(l, 40.0);
        if(smoothR > 0.0) combined.smooth(smoothR);
        combined.write(outName);

        if(fftFile != null) combined.writeFFT(fftFile);
    }
}
