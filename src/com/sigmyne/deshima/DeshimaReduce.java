package com.sigmyne.deshima;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.StringTokenizer;

import jnum.Util;

public class DeshimaReduce {

    static ArrayList<DeshimaData> scans = new ArrayList<>();
    static SourceSpectrum source = new SourceSpectrum();

    // Configurable settings
    static int rounds = 10;
    static int nodCycles = 2;
    static double spikeLevel = 6.0;
    static boolean cushion = false;

    static String outPath = "." + File.separator;
    static String sourceName = "source";
    static String logFile = null;
    static int probeChannel = 0;

    private static void usage() {
        PrintStream out = System.out;
        out.println("reduce -- DESHIMA data reduction (by Attila Kovacs)\n");
        out.println("Syntax: reduce [OPTIONS] filename [[OPTIONS] filename ...]");
        out.println("Options:");
        out.println("   -faint              For faint sources (loss of DC continuum).");
        out.println("   -rounds=<n>         Iterate <n> times (default: " + rounds + ").");
        out.println("   -nods=<n>           Split data into chunks of <n> nod cycles (default: " + nodCycles + ").");
        out.println("   -cushion            Flag an extra frame before/after chopper transitions.");
        out.println("   -despike=<S/N>      Despike residuals above given S/N (default: " + spikeLevel + ").");
        out.println("   -nonlinear          Solve for non-linear atmospheric response.");
        out.println("   -adr                Remove ADR temperature correlated signals.");
        out.println("   -noscanweights      Do not re-weight scan spectra before coadding.");
        out.println("   -noalias            Discard aliased channels with dual frequency response.");
        out.println("   -outpath=<path>     Output directory path (default: '" + outPath + "').");
        out.println("   -name=<string>      source name (default: '" + sourceName + "').");
        out.println("   -log=<path>         Log file path / name (default: '" + logFile + "').");
        out.println("   -diag               Write diagnostic output files (signals, gains, etc.).");
        out.println("   -covariance         Output covariance matrix in 'cov.fits'.");
        out.println("   -probe=<ch>         Write timestream / FFT for given channel index <ch>.");
        out.println();
        System.exit(0);
    }

    public static void main(String[] args) throws Exception {

        String path = System.getenv("DESHIMA");
        if(path != null) DeshimaData.resourcePath = path + File.separator + "resources";

        DeshimaData.bandpass = new DeshimaBandpass();

        // Switches
        boolean faint = false;
        boolean nonlinear = false;
        boolean adr = false;
        boolean scanWeight = true;
        boolean aliasing = true;
        boolean covariance = false;
        boolean diagnostics = false;

        if(args.length == 0) usage();

        for(String arg : args) {
            if(arg.charAt(0) == '-') {
                // parse command-line options.
                StringTokenizer tokens = new StringTokenizer(arg.substring(1), "= \t");
                String key = tokens.nextToken();

                if(key.equals("faint")) faint = true;
                else if(key.equals("noalias")) aliasing = false;
                else if(key.equals("cushion")) cushion = true;
                else if(key.equals("nonlinear")) nonlinear = true;
                else if(key.equals("adr")) adr = true;
                else if(key.equals("nods")) nodCycles = Integer.parseInt(tokens.nextToken());
                else if(key.equals("despike")) spikeLevel = Double.parseDouble(tokens.nextToken());
                else if(key.equals("noscanweights")) scanWeight = false;
                else if(key.equals("rounds")) rounds = Integer.parseInt(tokens.nextToken());
                else if(key.equals("outPath")) {
                    outPath = tokens.nextToken();
                    if(!outPath.endsWith(File.separator)) outPath += File.separator;
                }
                else if(key.equals("name")) sourceName = tokens.nextToken();
                else if(key.equals("log")) logFile = tokens.nextToken();
                else if(key.equals("diag")) diagnostics = true;
                else if(key.equals("probe")) probeChannel = Integer.parseInt(tokens.nextToken());
                else if(key.equals("covariance")) covariance = true;
                else if(key.equals("help")) usage();
                else System.err.println("Unknown option '" + key + "'");
            }
            else addScan(arg); // Add scan files from command-line
        }

        // Main reduction loop.
        for(int i = 0; i < rounds; i++) {
            System.out.println("Round " + (i + 1) + ":");

            if(!faint) solveSource(source, scanWeight && i > rounds / 2);

            for(DeshimaData data : scans) {
                data.calcChopResponse();

                // Solve for the atmosheric fluctuations, and gains
                // (optionally also for the nonlinear reaponse, if needed).
                data.decorrelate("sky", data.channels);
                data.calcGains("sky");

                // data.flagGains("sky", 0.1, 2.0);
                if(nonlinear) data.calcNonlinearity("sky");

                // For the first half of iterations solve for the spillover signal only,
                // assuming the precalculated gains. Then in the second half, keep the signal
                // fixed and solve got the actual gains. Feeding back gain solutions to the
                // signal model will make it degenerate with the 'sky' signal/gains...
                if(i < rounds / 2) data.decorrelate("spillover", data.channels);
                else data.calcGains("spillover");

                // Changes to the chop response due to sky opacity variations.
                data.calcResponseTo(data.getChoppedSkySignal());

                // ADR-temeprature related signals.
                if(adr) data.calcResponseTo(data.getADRSignal());

                // Remove detector 1/f drifts, over the specified number of chop cycles.
                data.levelChops(1);

                // The imprint of the chopper in the detector timestreams over a fill wheel rotation (2 chop cycles)
                data.extractChopWaveform();

                data.calcChannelWeights();
                System.out.print(" " + Util.f3.format(1000.0 * data.net));

                data.calcFrameWeights();
                data.checkFrameWeights(0.2, 2.0);

                if(i > 0) data.despike(spikeLevel);
                data.notchFilter(4096);
            }

            System.out.println();
        }

        if(faint) solveSource(source, scanWeight);

        if(aliasing) source.addAliasedBins(DeshimaData.bandpass);
        else source.removeAliasedBins(DeshimaData.bandpass);

        source.write(outPath + sourceName + ".dat");

        if(logFile != null) {
            for(DeshimaData data : scans) data.log(logFile);
        }

        if(diagnostics) {
            source.writeFFT(outPath + "source-fft.dat");

            DeshimaData data = scans.get(0);

            data.writeChannelData(outPath + "channel.dat");
            data.writeSignals(outPath);
            data.writeGains(outPath);
            data.writeChopWaveform(outPath);

            if(probeChannel > 0) {
                DeshimaChannel c = data.channels.get(probeChannel);

                // data.flagNod(-1);
                // data.flagOnSouce(false);

                data.writeChannelStream(c, outPath + "timestream.dat");
                data.writeFFT(c, 8192, outPath + "fft.dat");
            }
        }

        if(covariance) scans.get(0).new Covariance().write(outPath + "cov.fits");

        System.err.println();
    }

    private static void addScan(DeshimaData data) {
        data.init();
        scans.add(data);
    }

    private static void addScan(String filename) throws Exception {
        DeshimaData data = new DeshimaData();
        data.sourceName = sourceName;
        data.read(filename);
        data.flagChopperTransitions();
        if(cushion) data.cushionInvalidFrames();

        // data.flagChannels(321.0, 331.0);
        // data.flagChannels(366.0, 393.0);

        for(DeshimaChannel c : data.channels) source.addBin(c);

        if(nodCycles == 0) addScan(data);
        else for(DeshimaData segment : data.splitNods(nodCycles)) addScan(segment);
    }

    private static void solveSource(SourceSpectrum source, boolean weight) {
        // Resets the bins, saving the prior (base) model.
        source.reset();

        // A template for creating empty copies for the incremental source models,
        // with the same base solution.
        SourceSpectrum incremental = source.copy();

        // Derive a new model incrementally from each scan
        for(DeshimaData data : scans) {
            SourceSpectrum scanSource = incremental.copy();

            // Get incremental source change
            data.accumulateSource(scanSource);
            scanSource.norm();

            // Add base model (from prior iteration)
            scanSource.addBase();

            // Noise weight the scan spectrum
            if(weight) {
                // Calculate chi^2, but enforce >= 1 to be realistic
                double chi2 = Math.max(1.0, scanSource.getRobustDiffChi2());
                scanSource.scaleWeights(1.0 / chi2);
                // System.err.print(" [" + Util.f3.format(1.0 / chi2) + "]");
            }

            // Add to combined source
            source.add(scanSource);
        }

        // if(weight) System.err.print(" [SW]");

        // Remove the incremental source change from the timestreams
        for(DeshimaData data : scans) data.extractSource(source);
    }
}
