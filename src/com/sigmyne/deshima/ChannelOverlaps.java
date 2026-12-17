package com.sigmyne.deshima;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.StringTokenizer;

import jnum.Util;
import nom.tam.fits.Fits;

/**
 * Characterization of the overlapping spectral response of the DESHIMA channels
 * 
 * @author Attila Kovacs
 *
 */
public class ChannelOverlaps {
    Channel[] sorted;
    ArrayList<Step> steps = new ArrayList<>();
    double[] labels;

    public static void main(String[] args) throws Exception {
        ChannelOverlaps overlaps = new ChannelOverlaps();
        overlaps.read(args[0]);
        overlaps.matchIDs();
        overlaps.calc();
        overlaps.calcR();

        try(Fits fits = new Fits()) {
            double[][] g = overlaps.calc();
            fits.addHDU(Fits.makeHDU(g));
            fits.write("overlaps.fits");
            overlaps.write(g, "linegains.dat", 30.0);
        }

    }

    public double getID(double f) {
        double minD = Double.POSITIVE_INFINITY;
        double id = Double.NaN;

        for(double label : labels) {
            double d = Math.abs(f - label);
            if(d < minD) {
                minD = d;
                id = label;
            }
        }

        return id;
    }

    public void matchIDs() {

        for(Channel c : sorted) {
            double max = 0.0;
            Step maxStep = steps.get(0);

            for(Step step : steps) {
                if(step.response[c.idx] > max) {
                    max = step.response[c.idx];
                    maxStep = step;
                }
            }

            c.fc = getID(maxStep.f);
        }

        Arrays.sort(sorted);
    }

    public double[][] calc() {
        int n = sorted.length;

        double[][] C = new double[n][n];

        for(Step step : steps) {
            for(int i = 0; i < n; i++) {
                Channel c1 = sorted[i];
                if(Math.abs(c1.fc - step.f) > 20.0) continue;

                for(int j = 0; j < n; j++) {
                    Channel c2 = sorted[j];
                    if(Math.abs(c2.fc - step.f) > 20.0) continue;

                    C[i][j] += step.response[c1.idx] * step.response[c2.idx];
                }
            }
        }

        double[][] g = new double[n][n];

        for(int i = 0; i < n; i++) {
            for(int j = 0; j < n; j++) g[i][j] = C[i][j] / Math.sqrt(C[i][i] * C[j][j]);
        }

        return g;
    }

    public void calcR() {
        double df = Math.abs(steps.get(0).f - steps.get(steps.size() - 1).f) / (steps.size() - 1);

        for(int i = 0; i < sorted.length; i++) {
            Channel c = sorted[i];

            double I = 0.0;

            for(Step step : steps) {
                if(Math.abs(c.fc - step.f) > 20.0) continue;
                I += step.response[c.idx];
            }

            c.R = c.fc / (I * df);
        }
    }

    public void create(String header) {
        StringTokenizer tokens = new StringTokenizer(header);
        int n = tokens.countTokens() - 1;

        System.out.println("Found " + n + " channels");

        sorted = new Channel[n];
        labels = new double[n];

        tokens.nextToken();

        for(n = 0; tokens.hasMoreTokens();) {
            try {
                labels[n] = Double.parseDouble(tokens.nextToken());
                sorted[n] = new Channel(n, labels[n]);
                n++;
            }
            catch(NumberFormatException e) {}
        }

        System.out.println("Found " + n + " IDs");

        sorted = Arrays.copyOf(sorted, n);
        Arrays.sort(sorted);
    }

    public void read(String fileName) throws IOException {
        try(FileInputStream fis = new FileInputStream(fileName);
                InputStreamReader isr = new InputStreamReader(fis);
                BufferedReader in = new BufferedReader(isr)) {
            String line = null;
            while((line = in.readLine()) != null) {
                if(line.charAt(0) == '#') {
                    if(sorted == null) create(line);
                    continue;
                }

                StringTokenizer tokens = new StringTokenizer(line);
                if(tokens.countTokens() < sorted.length + 1) continue;

                steps.add(new Step(tokens));
            }
        }

        System.out.println("Found " + steps.size() + " steps");
    }

    public void write(double[][] g, String fileName, double Q) throws IOException {
        DecimalFormat f3 = new DecimalFormat("##0.000");

        int nFlag = 0;

        try(FileOutputStream fos = new FileOutputStream(fileName); PrintStream out = new PrintStream(fos)) {
            out.println("# ser\tFreq\teta_l\tR\tflag");

            for(int i = 0; i < sorted.length; i++) {
                Channel c = sorted[i];
                double sum = 0.0;
                int flag = 0;

                for(int j = 0; j < sorted.length; j++) {
                    sum += g[i][j];
                    double d = Math.abs(sorted[j].fc - c.fc);

                    if(g[i][j] > 0.1 && Q * d > c.fc) {
                        flag = 1;
                    }
                }

                if(flag != 0) nFlag++;

                out.println(c.idx + "\t" + f3.format(c.fc) + "\t" + Util.f5.format(1.0 / sum) + "\t" + f3.format(c.R) + "\t" + flag);
            }
        }

        System.out.println("Flagged " + nFlag + " crosstalkers");
    }

    class Step {
        double f;
        double[] response;

        Step(StringTokenizer tokens) {
            f = Double.parseDouble(tokens.nextToken());
            response = new double[sorted.length];
            for(int i = 0; i < response.length; i++) {
                response[i] = Double.parseDouble(tokens.nextToken());
                if(response[i] > 1.0) response[i] = 0.0;
            }
        }
    }

    class Channel implements Comparable<Channel> {
        double fc;
        double R;
        int idx;

        Channel(int i, double f) {
            idx = i;
            fc = f;
        }

        @Override
        public int compareTo(Channel other) { return Double.compare(fc, other.fc); }

    }
}
