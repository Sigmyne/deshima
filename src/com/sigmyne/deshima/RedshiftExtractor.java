package com.sigmyne.deshima;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Hashtable;
import java.util.StringTokenizer;

import com.sigmyne.deshima.SourceSpectrum.Bin;
import com.sigmyne.deshima.SourceSpectrum.Continuum;

import jnum.data.DataPoint;
import jnum.math.specialfunctions.CumulativeNormalDistribution;

public class RedshiftExtractor {

    public static double R = 300.0;
    public static double threshold = 3.0;
    public static double zmax = 6.0;
    public static double binsCorr = 1.1;
    public static String outName = "zslice.dat";

    public static void usage() {
        PrintStream out = System.out;
        out.println("zextract -- DESHIMA redshift extraction by (Attila Kovacs)\n");
        out.println("Syntax: extract [OPTIONS] source-spectrum");
        out.println("Options:");
        out.println("   -R=<x>              Assume spectral resolving power of <x> (default: 300).");
        out.println("   -zmax=<x>           Maximum redshift to test (default: 6.0).");
        out.println("   -level=<x>          Minimum stacked S/N for detection candidated (default: 3.0).");
        out.println("   -bcorr=<x>          Aggregate noise correlation across bins (default: 1.1).");
        out.println("   -out=<filename>     Output filename for source (default: 'zslice.dat').");
        out.println();
        System.exit(0);
    }

    public static void main(String[] args) throws Exception {
        SourceSpectrum source = new SourceSpectrum();

        if(args.length < 1) usage();

        for(String arg : args) {
            if(arg.charAt(0) == '-') {
                StringTokenizer tokens = new StringTokenizer(arg.substring(1), "= \t");
                String key = tokens.nextToken();
                if(key.equals("R")) R = Double.parseDouble(tokens.nextToken());
                else if(key.equals("zmax")) zmax = Double.parseDouble(tokens.nextToken());
                else if(key.equals("level")) threshold = Double.parseDouble(tokens.nextToken());
                else if(key.equals("bcorr")) binsCorr = Double.parseDouble(tokens.nextToken());
                else if(key.equals("out")) outName = tokens.nextToken();
                else if(key.equals("help")) usage();
                else System.err.println("Unknown option '" + key + "'");
            }
            else source.read(arg);
        }

        zExtract(source).write("zslice.dat");
    }

    public static SourceSpectrum zExtract(SourceSpectrum spec) {
        SourceSpectrum slices = new SourceSpectrum();

        // CO ladder coefficients.
        double B = 57.6360;
        double D = 0.000183;

        int bins = 0;

        // Raw chi^2 over the spectrum
        for(Bin c : spec.bins) {
            if(c.frequency > 320.0 && c.frequency < 330.0) c.weight = 0.0;
            else if(c.frequency > 370.0 && c.frequency < 390.0) c.weight = 0.0;
            else bins++;
        }

        for(double z = 0.0; z < zmax; z = (1.0 + z) * (1.0 + 1.0 / R) - 1.0) {
            SourceSpectrum base = new SourceSpectrum();
            ArrayList<Bin> coBins = new ArrayList<>();
            Hashtable<Integer, DataPoint> jFlux = new Hashtable<>();

            Bin bin = new Bin();
            bin.frequency = z;

            for(Bin c : spec.bins) if(c.weight > 0.0) {
                int j = (int) Math.round(0.5 * c.frequency * (1.0 + z) / B);
                double fJ = 2.0 * B * j + 4.0 * D * j * j * j;
                double f = fJ / (1.0 + z);

                if(Math.abs(f - c.frequency) < 0.5 * f / R) {
                    coBins.add(c);
                    if(!jFlux.contains(j)) jFlux.put(j, new DataPoint());
                }
                else base.bins.add(c);
            }

            Continuum cont = base.fitContinuum(3);

            for(Bin c : coBins) {
                bin.flux += c.weight * (c.flux - cont.valueAt(c.frequency));
                bin.weight += c.weight;
                bin.time += c.time;

                int j = (int) Math.round(0.5 * c.frequency * (1.0 + z) / B);
                jFlux.get(j).average(c.flux - cont.valueAt(c.frequency), c.weight);
            }

            bin.flux /= bin.weight;

            double s2n = bin.s2n();
            if(s2n < threshold) {
                bin.weight = 0.0;
                bin.time = Double.NaN;
            }

            slices.bins.add(bin);

            if(bin.weight > 0.0) {
                double dchi2 = 0.0;

                // The detection confidence (based on S/N alone)
                double P = 1.0;

                if(bin.s2n() < 10.0) {
                    double P1 = CumulativeNormalDistribution.at(bin.s2n());
                    P *= Math.pow(P1, bins / binsCorr);
                }

                for(DataPoint fJ : jFlux.values()) {
                    double dF = fJ.value() - bin.flux;
                    double dev = dF / Math.hypot(0.3 * bin.flux, fJ.rms());
                    dchi2 += dev * dev;
                }

                // Chi^2 distribution tail estimate using Chernoff bounds estimation. (whole spectrum)
                double zeta = cont.remove().getChi2() / 4.0;
                P *= Math.pow(zeta * Math.exp(1.0 - zeta), 0.5 * base.countValid() / binsCorr);

                // Chi^2 tail on CO ladder only
                zeta = dchi2 / coBins.size();
                P *= Math.pow(zeta * Math.exp(1.0 - zeta), 0.5 * coBins.size() / binsCorr);

                // Store probability in exposure time slot (4th column).
                bin.time = P;
            }
        }

        return slices;
    }
}
