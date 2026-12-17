package com.sigmyne.deshima;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.StringTokenizer;

/**
 * The optical bandpass (low-pass) response of the DESHIMA filterstack. It is read from a data file, after which it can return the relative throughput for a
 * given frequency based on the nearest measurement (or modeling) of the bandpass.
 * 
 * @author Attila Kovacs
 */
public class DeshimaBandpass {
    private double[] bp;
    private double from = Double.NaN, fres = Double.NaN;

    public DeshimaBandpass() throws IOException { read(fileName); }

    public void read(String name) throws IOException {
        try(FileInputStream fis = new FileInputStream(DeshimaData.resourcePath + File.separator + name);
                InputStreamReader isr = new InputStreamReader(fis);
                BufferedReader in = new BufferedReader(isr)) {

            ArrayList<Double> values = new ArrayList<>();
            double fGHz = Double.NaN;
            String line = null;

            while((line = in.readLine()) != null) {
                if(line.charAt(0) == '#') continue;

                StringTokenizer tokens = new StringTokenizer(line);
                if(tokens.countTokens() < 2) continue;

                fGHz = 1e-9 * Double.parseDouble(tokens.nextToken());
                if(Double.isNaN(from)) from = fGHz;

                values.add(Double.parseDouble(tokens.nextToken()));
            }

            fres = (fGHz - from) / (values.size() - 1);

            System.out.println("Bandpass from " + from + " -- " + fGHz + " GHz, in steps of " + fres + " GHz");

            bp = new double[values.size()];
            for(int i = 0; i < bp.length; i++) bp[i] = values.get(i);
        }

    }

    public double valueAt(double fGHz) {
        if(fGHz >= from && fGHz <= from + bp.length * fres) {
            int i = (int) Math.round((fGHz - from) / fres);
            return bp[i];
        }
        return Double.NaN;
    }

    public static String fileName = "QOfilterstack.dat";

}
