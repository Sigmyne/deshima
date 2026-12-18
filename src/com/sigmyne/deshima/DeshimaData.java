package com.sigmyne.deshima;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.io.PrintWriter;
import java.io.RandomAccessFile;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Calendar;
import java.util.Collection;
import java.util.GregorianCalendar;
import java.util.Hashtable;
import java.util.StringTokenizer;
import java.util.stream.IntStream;

import jnum.Unit;
import jnum.Util;
import jnum.astro.EquatorialCoordinates;
import jnum.astro.HorizontalCoordinates;
import jnum.fft.FloatFFT;
import nom.tam.fits.BasicHDU;
import nom.tam.fits.BinaryTable;
import nom.tam.fits.BinaryTableHDU;
import nom.tam.fits.Fits;
import nom.tam.fits.FitsDate;
import nom.tam.fits.Header;
import nom.tam.fits.header.Standard;

/**
 * Container of timestream data for DESHIMA.
 * 
 * @author Attila Kovacs
 */
public class DeshimaData implements Cloneable {
    /** Description if the detector channels for which timestreams are provided */
    ArrayList<DeshimaChannel> channels = new ArrayList<>();

    /** The list of frames, each which contain the samples for all channels at a given time */
    ArrayList<DeshimaFrame> frames = new ArrayList<>();

    /** Modeled signals */
    Hashtable<String, Signal> signals = new Hashtable<>();

    /** [s] The samnpling interval of the timestream data. */
    double samplingInterval;

    long obsStart;
    String sourceName;
    EquatorialCoordinates coords;

    /** The bandpass response of the optical filterstack */
    public static DeshimaBandpass bandpass;

    /** [K s^{0.5}] Characteristic Noise equivalent Temperature (NET) */
    double net = Double.NaN;

    /** Number of chop cycles to model for the chopper response */
    private int waveCycles = 2;

    @Override
    protected DeshimaData clone() {
        try {
            return (DeshimaData) super.clone();
        }
        catch(CloneNotSupportedException e) {
            return null;
        }
    }

    private void validate() {
        int nalpha = 0, nbeta = 0, lastNod = 0;
        int lastChop = 0;
        int chopCount = 0;

        for(DeshimaFrame f : frames) if(f.isValid) {
            if(f.nod != lastNod) {
                if(f.nod == 1) nalpha++;
                else if(f.nod == -1) nbeta++;
                lastNod = f.nod;
            }

            if(f.nod != 0) {
                if(f.chop != lastChop) {
                    if(f.chop > 0) f.chopCycleStart = chopCount++;
                    lastChop = f.chop;
                }
            }
        }

        System.out.println("Duration " + Util.f2.format(frames.size() * samplingInterval / Unit.min) + " minutes");
        System.out.println("Nods: " + nalpha + " / " + nbeta);
    }

    /**
     * Reads the timestream data from the specified file. Currently, it handles timestreams both in FITS format (if the final name contains ".fits" or ".fz"
     * extension -- case insensitive); and the old CSV format.
     * 
     * @param filename
     *                     The file name / path.
     * 
     * @throws Exception
     *                       if the file couuld not be read.
     * 
     * @see #read(Fits)
     * @see #splitNods(int)
     * @see #init()
     */
    public void read(String filename) throws Exception {
        String lc = filename.toLowerCase();

        if(lc.contains(".fits") || lc.contains(".fz")) {
            try(Fits fits = new Fits(filename);) {
                read(fits);
            }
            return;
        }

        try(BufferedReader in = new BufferedReader(new InputStreamReader(new FileInputStream(filename)))) {
            String line = in.readLine();
            StringTokenizer tokens = new StringTokenizer(line, ",");

            tokens.nextToken(); // time
            tokens.nextToken(); // state
            tokens.nextToken(); // state cont.
            tokens.nextToken(); // phase

            int nc = 0;

            while(tokens.hasMoreTokens()) {
                DeshimaChannel c = new DeshimaChannel();
                c.frequency = Double.parseDouble(tokens.nextToken());
                c.idx = nc++;
                channels.add(c);
            }

            System.out.println("Found " + channels.size() + " channels.");

            samplingInterval = 1.0 / 158.94571940104166;
            double t0 = Double.NaN;
            int empties = 0;

            while((line = in.readLine()) != null) {
                DeshimaFrame f = new DeshimaFrame();
                try {
                    f.read(line, channels);

                    if(frames.isEmpty()) {
                        if(!f.isValid) continue;
                        t0 = f.time;
                    }
                    else while(f.time > t0 + (frames.size() + 1.5) * samplingInterval) {
                        DeshimaFrame blank = new DeshimaFrame();
                        blank.time = t0 + frames.size() * samplingInterval;
                        blank.isValid = false;
                        blank.data = new float[channels.size()];
                        blank.weight = 0.0;
                        blank.dataFlag = new byte[channels.size()];
                        Arrays.fill(blank.dataFlag, DeshimaFrame.FLAG_AWOL);
                        frames.add(blank);
                        empties++;
                    }

                    f.idx = frames.size();
                    frames.add(f);
                }
                catch(IllegalStateException e) {}
            }

            System.out.println("Read " + frames.size() + " frames (incl. " + empties + " empties inserted)");
            validate();
        }
    }

    private void readPrimaryHDU(BasicHDU<?> hdu) throws Exception {
        Header h = hdu.getHeader();
        sourceName = h.getStringValue(Standard.OBJECT, "unknown");
        obsStart = new FitsDate(h.getStringValue(Standard.DATE_OBS)).toDate().getTime();
        coords = new EquatorialCoordinates(h.getDoubleValue("RA") * Unit.deg, h.getDoubleValue("DEC") * Unit.deg);
    }

    private void readInstrumentHDU(BinaryTableHDU hdu) throws Exception {
        int sideCol = hdu.findColumn("Chip_side");
        int flagCol = hdu.findColumn("Flag");
        int freqCol = hdu.findColumn("Frequency");
        int couplingCol = hdu.findColumn("eta_line");
        int qCol = hdu.findColumn("Q");
        int p0Col = hdu.findColumn("Cal_p0");
        int T0Col = hdu.findColumn("Cal_T0");
        int effCol = hdu.findColumn("Cal_eta_f");

        channels.clear();

        hdu.getKernel();
        BinaryTable tab = hdu.getData();

        for(int i = 0; i < hdu.getNRows(); i++) {
            DeshimaChannel c = new DeshimaChannel();
            c.idx = i;
            c.frequency = tab.getDouble(i, freqCol);
            c.flags = (int) tab.getLong(i, flagCol);
            c.chipSide = (int) tab.getLong(i, sideCol);
            c.lineCoupling = (float) tab.getDouble(i, couplingCol);
            c.Q = (float) tab.getDouble(i, qCol);
            c.p0 = (float) tab.getDouble(i, p0Col);
            c.T0 = (float) tab.getDouble(i, T0Col);
            c.eta_f = (float) tab.getDouble(i, effCol);
            channels.add(c);
        }

        System.out.println("Found " + channels.size() + " channels.");
    }

    private void readDataHDU(BinaryTableHDU hdu) throws Exception {
        Header h = hdu.getHeader();
        samplingInterval = 1.0 / h.getDoubleValue("SAMPFREQ");

        int timeCol = hdu.findColumn("Time_offset");
        int mjdCol = hdu.findColumn("MJD");
        int dataCol = hdu.findColumn("Data");
        int chopCol = hdu.findColumn("Chop");
        int nodCol = hdu.findColumn("Nod");
        int flagCol = hdu.findColumn("Flag");
        int azCol = hdu.findColumn("Azimuth");
        int elCol = hdu.findColumn("Elevation");
        int apwvCol = hdu.findColumn("APEX_PWV");
        int pwvCol = hdu.findColumn("Inferred_PWV");
        int pCol = hdu.findColumn("Pressure");
        int humidCol = hdu.findColumn("Humidity");
        int tambCol = hdu.findColumn("T_amb");
        int tcabCol = hdu.findColumn("T_cabin");
        int adrCol = hdu.findColumn("ADR");

        hdu.getKernel();
        BinaryTable tab = hdu.getData();

        frames.clear();

        for(int i = 0; i < hdu.getNRows(); i++) {
            DeshimaFrame f = new DeshimaFrame();

            f.time = tab.getDouble(i, timeCol);
            f.mjd = tab.getDouble(i, mjdCol);
            f.data = (float[]) tab.getArrayElementAs(i, dataCol, float.class);
            f.dataFlag = new byte[f.data.length];

            int flag = (int) tab.getLong(i, flagCol);
            f.isValid = (flag == 0);
            if(!f.isValid) Arrays.fill(f.dataFlag, DeshimaFrame.FLAG_AWOL);

            f.horizontal = new HorizontalCoordinates(tab.getDouble(i, azCol) * Unit.deg, tab.getDouble(i, elCol) * Unit.deg);
            f.apexPWV = (float) tab.getDouble(i, apwvCol);
            f.pwv = (float) tab.getDouble(i, pwvCol);

            f.Tamb = (float) tab.getDouble(i, tambCol);
            f.pressure = 1e-5F * (float) tab.getDouble(i, pCol);
            f.humidity = 0.01F * (float) tab.getDouble(i, humidCol);

            f.Tcabin = (float) tab.getDouble(i, tcabCol);
            f.Tadr = (float) tab.getDouble(i, adrCol);

            String chop = tab.getString(i, chopCol).toUpperCase();
            if(chop.equals("A")) f.chop = 1;
            else if(chop.equals("B")) f.chop = -1;
            else {
                f.chop = 0;
                f.isValid = false;
            }

            String nod = tab.getString(i, nodCol).toUpperCase();
            if(nod.equals("A")) f.nod = 1;
            else if(nod.equals("B")) f.nod = -1;
            else {
                f.nod = 0;
                f.isValid = false;
            }

            frames.add(f);
        }

        System.out.println("Read " + frames.size() + " frames");

        validate();
    }

    /**
     * Reads the timestream data from the specified FITS input.
     * 
     * @param fits
     *                 The FITS input containing the instrument description and timestream data
     * 
     * @throws Exception
     *                       if the data could not be read from the specified FITS input.
     * 
     * @see #read(String)
     * @see #splitNods(int)
     * @see #init()
     * 
     */
    public void read(Fits fits) throws Exception {
        readPrimaryHDU(fits.readHDU());
        readInstrumentHDU((BinaryTableHDU) fits.readHDU());
        readDataHDU((BinaryTableHDU) fits.readHDU());
    }

    private DeshimaData getEmptyClone() {
        DeshimaData empty = clone();
        empty.channels = new ArrayList<>();
        empty.frames = new ArrayList<>();
        empty.signals = new Hashtable<>();
        for(DeshimaChannel c : channels) empty.channels.add(c.clone());
        return empty;
    }

    /**
     * Splits the data into multiple shorter integrations, each containing up to the specified number of nod cycles.
     * 
     * @param nNods
     *                  The maximum number of nod cycles (A + B) in the split integrations.
     * 
     * @return A list of the integrations resulting from the split.
     */
    public ArrayList<DeshimaData> splitNods(int nNods) {
        ArrayList<DeshimaData> split = new ArrayList<>();

        DeshimaData current = null;
        double startTime = 0.0;
        int n = 0, firstNod = 0, lastNod = 0;

        for(DeshimaFrame f : frames) {
            if(f.nod != 0) {
                if(firstNod == 0) {
                    firstNod = f.nod;
                    lastNod = f.nod;
                }
                else if(f.nod != lastNod) {
                    lastNod = f.nod;

                    if(lastNod == firstNod) {
                        if(++n == nNods) {
                            split.add(current);
                            current = null;
                            n = 0;
                        }
                    }
                }
            }

            if(current == null) {
                if(!f.isValid) continue;

                current = getEmptyClone();
                current.obsStart += Math.round(1000.0 * f.time);
                startTime = f.time;
            }

            f.time -= startTime;
            f.idx = current.frames.size();

            current.frames.add(f);
        }

        split.add(current);

        System.out.println("Split into " + split.size() + " chunks.");

        return split;
    }

    /**
     * Initializes the data after reading or splitting.
     * 
     * @see #read(String)
     * @see #splitNods(int)
     */
    public void init() {
        level();
        setSpilloverGains();
    }

    private void setSpilloverGains() {
        Signal s = new Signal("spillover", channels);
        double ave = 0.0;

        for(DeshimaChannel c : channels) {
            double fr = c.frequency / 300.0;
            double bp1 = bandpass.valueAt(c.frequency); // filter response at fundamental
            double bp2 = bandpass.valueAt(2.0 * c.frequency); // filter response at first harmonic

            s.gain[c.idx] = (float) (bp1 / (fr));
            s.gain[c.idx] += (float) (bp2 / (4.0 * fr * fr));
            s.gain[c.idx] /= bp1 + bp2;

            ave += s.gain[c.idx];
        }

        ave /= channels.size();
        for(DeshimaChannel c : channels) s.gain[c.idx] -= ave;
    }

    public void writeChannelStream(DeshimaChannel c, String filename) throws IOException {
        try(PrintWriter out = new PrintWriter(new FileOutputStream(filename))) {
            for(DeshimaFrame f : frames) {
                out.println(Util.f5.format(f.time) + "\t" + (f.isValid && f.dataFlag[c.idx] == 0 ? Util.f5.format(f.data[c.idx]) : Float.NaN));
            }
        }
    }

    public float[] timestream(DeshimaChannel c) {
        float[] series = new float[frames.size()];
        frames.parallelStream().filter(f -> f.isValid && f.dataFlag[c.idx] == 0).forEach(f -> series[f.idx] = f.data[c.idx]);
        return series;
    }

    public Signal getSignal(String name, ArrayList<DeshimaChannel> selection) {
        Signal s = signals.get(name);
        if(s != null) return s;

        s = new Signal(name, selection);
        Arrays.fill(s.gain, 1.0F);
        signals.put(name, s);
        return s;
    }

    public Signal getChopSignal(int mod2) {
        String name = "chop-" + mod2;
        Signal s = signals.get(name);
        if(s != null) return s;

        s = new Signal(name, channels);
        int cycle = 0;

        for(DeshimaFrame f : frames) {
            if(f.chopCycleStart > 0) cycle = f.chopCycleStart;
            if(f.isValid && f.nod != 0 && (cycle & 1) == mod2) s.value[f.idx] = f.chop;
        }
        signals.put(s.name, s);
        return s;
    }

    public Signal getChoppedSkySignal() {
        Signal s = signals.get("chopped-sky");
        if(s != null) return s;

        Signal sky = signals.get("sky");

        final Signal choppedSky = new Signal("chopped-sky", channels);
        frames.parallelStream().filter(f -> f.isValid).forEach(f -> choppedSky.value[f.idx] = f.chop * sky.value[f.idx]);
        signals.put(choppedSky.name, choppedSky);
        return choppedSky;
    }

    public Signal getADRSignal() {
        String name = "adr";
        Signal s = signals.get(name);
        if(s != null) return s;

        Signal adr = new Signal(name, channels);

        float ave = (float) frames.parallelStream().filter(f -> f.isValid).mapToDouble(f -> f.Tadr).average().orElse(0.0);

        frames.parallelStream().forEach(f -> adr.value[f.idx] = f.Tadr - ave);

        signals.put(adr.name, adr);
        return adr;
    }

    public DeshimaChannel[] getSortedChannels() {
        DeshimaChannel[] sorted = new DeshimaChannel[channels.size()];
        channels.toArray(sorted);
        Arrays.sort(sorted);
        return sorted;
    }

    public void writeFFT(DeshimaChannel c, int windowSize, String filename) throws IOException {
        FloatFFT fft = new FloatFFT();
        double[] P = fft.averagePower(timestream(c), windowSize);

        double df = 1.0 / (samplingInterval * windowSize);

        try(PrintWriter out = new PrintWriter(new FileOutputStream(filename))) {
            for(int i = 0; i < P.length; i++) out.println(Util.f5.format(i * df) + "\t" + Util.e5.format(P[i]));

            System.err.println("Written " + filename);
        }
    }

    public void writeChannelData(String filename) throws IOException {
        try(PrintWriter out = new PrintWriter(new FileOutputStream(filename))) {
            Signal sky = signals.get("sky");
            Signal chop = signals.get("chop-0");

            for(DeshimaChannel c : getSortedChannels()) out.println(c.idx + "\t" + Util.f5.format(c.frequency) + "\t" + Util.f5.format(sky.gain[c.idx]) + " \t"
                    + Util.f5.format(sky.nonlinear[c.idx]) + "\t" + Util.e5.format(chop == null ? 0.0 : chop.gain[c.idx]) + "\t" + Util.e5.format(c.weight));

            System.err.println("Written " + filename);
        }
    }

    public void writeSignals(String path) throws IOException { for(String name : signals.keySet()) signals.get(name).write(path); }

    public void writeGains(String path) throws IOException { for(String name : signals.keySet()) signals.get(name).writeGains(path); }

    public void writeChopWaveform(String path) throws IOException {
        String fileName = path + "chopwave.dat";

        try(FileOutputStream fos = new FileOutputStream(fileName); PrintStream out = new PrintStream(fos)) {
            int n = channels.get(0).chopWaveform.length;

            for(int i = 0; i < n; i++) {
                out.print(i + "\t");
                for(DeshimaChannel c : channels) out.print(Util.e5.format(c.chopWaveform[i]) + "\t");
                out.println();
            }

            System.err.println("Written " + fileName);
        }
    }

    public ArrayList<DeshimaChannel> getChannelsByFrequency(double fromf, double tof) {
        ArrayList<DeshimaChannel> selection = new ArrayList<>();
        for(DeshimaChannel c : channels) if(c.frequency >= fromf && c.frequency < tof) selection.add(c);
        return selection;
    }

    public void flagChannels(Collection<DeshimaChannel> channels) { channels.forEach(c -> c.isValid = false); }

    public void flagChannels(double fromf, double tof) { flagChannels(getChannelsByFrequency(fromf, tof)); }

    public void flagChopperTransitions() {
        int chop = frames.get(0).chop;
        for(int t = 1; t < frames.size(); t++) {
            DeshimaFrame f = frames.get(t);

            if(f.isValid && f.chop != chop) {
                DeshimaFrame prior = frames.get(t - 1);
                prior.isValid = false;
                if(prior.isValid) f.isValid = false; // avoid flagging around previously flagged transitions again.
                chop = f.chop;
            }
        }
    }

    void cushionInvalidFrames() {
        for(int i = 0; i < frames.size() - 1; i++) if(!frames.get(i + 1).isValid) frames.get(i).isValid = false;
        for(int i = frames.size(); --i > 0;) if(!frames.get(i - 1).isValid) frames.get(i).isValid = false;
    }

    public void level() { channels.parallelStream().forEach(c -> c.level(frames)); }

    public void notchFilter(int windowSize) { channels.parallelStream().forEach(c -> c.notchFilter(frames, windowSize)); }

    public void levelChops(int cycles) { channels.parallelStream().forEach(c -> c.levelChops(frames, cycles)); }

    public void decorrelate(String signalName, ArrayList<DeshimaChannel> selection) {
        final Signal s = getSignal(signalName, selection);
        s.clearChannelDeps();
        frames.parallelStream().forEach(f -> f.decorrelate(s));
        s.applyChannelDeps();
    }

    public void calcGains(String signalName) {
        Signal s = signals.get(signalName);
        if(s == null) throw new IllegalStateException("No signal for name '" + signalName + "'");
        s.clearFrameDeps();
        s.selection.parallelStream().forEach(c -> c.solveGains(s, frames));
        s.applyFrameDeps();
    }

    public void flagGains(String signalName, double min, double max) {
        Signal s = signals.get(signalName);
        if(s == null) throw new IllegalStateException("No signal for name '" + signalName + "'");
        s.selection.parallelStream().forEach(c -> c.flagGain(s, min, max));
    }

    public void calcNonlinearity(String signalName) {
        Signal s = signals.get(signalName);
        if(s == null) throw new IllegalStateException("No signal for name '" + signalName + "'");
        s.clearNLFrameDeps();
        s.selection.parallelStream().forEach(c -> c.solveNonlinearity(s, frames));
        s.applyNLFrameDeps();
    }

    public void calcChopResponse() {
        // Solve for each side of the chopper wheel separately
        final Signal chop0 = getChopSignal(0);
        final Signal chop1 = getChopSignal(1);

        chop0.clearFrameDeps();
        chop1.clearFrameDeps();

        channels.parallelStream().forEach(c -> c.solveGains(chop0, frames));
        channels.parallelStream().forEach(c -> c.solveGains(chop1, frames));
    }

    public void calcResponseTo(final Signal signal) { channels.parallelStream().forEach(c -> c.solveGains(signal, frames)); }

    public void extractChopWaveform() {
        int samples = (int) Math.ceil(waveCycles / (samplingInterval * CHOPPER_FREQUENCY));
        channels.parallelStream().forEach(c -> c.chopWaveform(frames, waveCycles, samples));
    }

    public void accumulateSource(SourceSpectrum source) {
        final Signal sky = signals.get("sky");
        channels.parallelStream().forEach(c -> c.accumulateSource(frames, sky, source, samplingInterval));
    }

    public void extractSource(SourceSpectrum source) {
        final Signal sky = signals.get("sky");
        channels.parallelStream().forEach(c -> c.syncSource(frames, sky, source, samplingInterval));
    }

    public void calcChannelWeights() {
        final Collection<Signal> sigs = signals.values();
        channels.parallelStream().forEach(c -> c.calcWeight(frames, sigs));

        double avew = channels.stream().filter(c -> c.isValid).mapToDouble(c -> c.weight).average().orElse(0.0);
        net = Math.sqrt(samplingInterval / avew);
    }

    public void calcFrameWeights() {
        final Collection<Signal> sigs = signals.values();
        frames.parallelStream().forEach(f -> f.calcWeight(channels, sigs));
    }

    public void checkFrameWeights(double min, double max) {
        frames.parallelStream().forEach(f -> {
            if(!Double.isFinite(f.weight) || f.weight < min) f.weight = 0.0;
            else if(f.weight > max) f.weight = max;
        });

        double avew = frames.parallelStream().filter(f -> f.isValid).mapToDouble(f -> f.weight).average().orElse(1.0);
        frames.parallelStream().forEach(f -> f.weight /= avew);
    }

    public void despike(double level) { frames.parallelStream().forEach(f -> f.despike(channels, level)); }

    public DeshimaFrame getFirstValid() {
        for(int i = 0; i < frames.size(); i++) if(frames.get(i).isValid) return frames.get(i);
        return null;
    }

    public DeshimaFrame getLastValid() {
        for(int i = frames.size(); --i >= 0;) if(frames.get(i).isValid) return frames.get(i);
        return null;
    }

    public void log(String fileName) throws IOException {
        try(RandomAccessFile out = new RandomAccessFile(fileName, "rw")) {
            if(out.length() > 0) out.seek(out.length());
            else out.writeBytes(getLogHeader());
            out.writeBytes(getLogLine());
            System.out.println("Logged to " + fileName);
        }
    }

    private String getLogHeader() { return "# Yr  M  D  H  M Source           mins nch     Az   El   Tamb humid APEX  PWV   NET valid%\n"; }

    private String getLogLine() {
        DecimalFormat d2 = new DecimalFormat("00");
        DecimalFormat d3 = new DecimalFormat("000");

        DeshimaFrame first = getFirstValid();
        DeshimaFrame last = getLastValid();

        double az = 0.5 * (first.horizontal.azimuth() + last.horizontal.azimuth()) / Unit.deg;
        double el = 0.5 * (first.horizontal.elevation() + last.horizontal.elevation()) / Unit.deg;
        double Tamb = 0.5 * (first.Tamb + last.Tamb);
        double humidity = 0.5 * (first.humidity + last.humidity);
        double apexPWV = 0.5 * (first.apexPWV + last.apexPWV);
        double pwv = 0.5 * (first.pwv + last.pwv);

        double minutes = (frames.size() * samplingInterval) / 60.0;
        int valids = 0;

        valids = (int) frames.parallelStream().filter(f -> f.isValid && f.weight > 0.0).count();

        double validFrac = (double) valids / frames.size();

        // date / name / duration / channels / az / el / Tamb / hum / PWV1 / PWV2 / NET

        Calendar date = new GregorianCalendar();
        date.setTimeInMillis(obsStart + Math.round(1000.0 * first.time));

        return date.get(Calendar.YEAR) + " " + d2.format(date.get(Calendar.MONTH)) + " " + d2.format(date.get(Calendar.DAY_OF_MONTH)) + " "
                + d2.format(date.get(Calendar.HOUR_OF_DAY)) + " " + d2.format(date.get(Calendar.MINUTE)) + " " + String.format("%-15s", sourceName) + " "
                + String.format("%5.1f", minutes) + " " + d3.format(channels.size()) + " " + String.format("%6.1f", az) + " " + String.format("%4.1f", el) + " "
                + Util.f2.format(Tamb) + " " + String.format("%5.1f", humidity) + " " + String.format("%4.2f", apexPWV) + " " + String.format("%4.2f", pwv)
                + " " + Util.f3.format(1000.0 * net) + " " + String.format("%6.2f", validFrac) + "\n";

    }

    /**
     * <p>
     * A time variant signal with sampling that matches the data. It may be a signal derived from the data, or one provided from other sources (such as
     * thermometry or telemetry). Signals with known (or assumed) detector reponses can be decorrelated, and/or may be used to derive detector responses to
     * them, including non-linear responses also.
     * </p>
     * <p>
     * One may iterate solving signals and channel responses (gains and nonlinearities) to obtain self-consistent solution to these.
     * </p>
     * 
     * 
     * @author Attila Kovacs
     */
    public class Signal {
        String name;
        ArrayList<DeshimaChannel> selection;

        float[] value, weight;
        float[] gain, nonlinear;
        float[] channelDep, frameDep, nlFrameDep;

        boolean solvedSignal[], solvedGains[], solvedNL[];

        @SuppressWarnings("unchecked")
        public Signal(String name, ArrayList<DeshimaChannel> selection) {
            this.name = name;
            this.selection = (ArrayList<DeshimaChannel>) selection.clone();

            value = new float[frames.size()];
            weight = new float[frames.size()];

            gain = new float[channels.size()];
            nonlinear = new float[channels.size()];

            frameDep = new float[frames.size()];
            nlFrameDep = new float[frames.size()];
            channelDep = new float[channels.size()];

            solvedSignal = new boolean[frames.size()];
            solvedGains = new boolean[channels.size()];
            solvedNL = new boolean[channels.size()];
        }

        private void clearFrameDeps() {
            Arrays.fill(frameDep, 0.0F);
            frames.parallelStream().forEach(f -> f.dp = 0.0);
        }

        private void clearNLFrameDeps() {
            Arrays.fill(nlFrameDep, 0.0F);
            frames.parallelStream().forEach(f -> f.dp = 0.0);
        }

        private void clearChannelDeps() {
            Arrays.fill(channelDep, 0.0F);
            channels.stream().forEach(c -> c.dp = 0.0);
        }

        private void applyFrameDeps() {
            frames.parallelStream().forEach(f -> {
                frameDep[f.idx] = (float) f.dp;
                f.dp = 0.0;
            });
        }

        private void applyNLFrameDeps() {
            frames.parallelStream().forEach(f -> {
                nlFrameDep[f.idx] = (float) f.dp;
                f.dp = 0.0;
            });
        }

        private void applyChannelDeps() {
            channels.stream().forEach(c -> {
                channelDep[c.idx] = (float) c.dp;
                c.dp = 0.0;
            });
        }

        public void printStats() {
            double sum = 0.0, sum2 = 0.0;
            int n = 0;

            for(DeshimaFrame f : frames) if(f.isValid) {
                sum += value[f.idx];
                sum2 += value[f.idx] * value[f.idx];
                n++;
            }

            System.out.print(" [" + Util.f5.format(sum / n) + ":" + Util.f5.format(Math.sqrt(sum2 / n - sum / n * sum / n)) + "]");
        }

        public void add(Signal s) { for(int t = 0; t < frames.size(); t++) value[t] += s.value[t]; }

        public void write(String path) throws IOException {
            String fileName = path + name + "-signal.dat";
            try(PrintWriter out = new PrintWriter(new FileOutputStream(fileName))) {
                for(DeshimaFrame f : frames) out.println(Util.f5.format(f.time) + "\t" + Util.e5.format(f.isValid && f.weight > 0.0 ? value[f.idx] : Double.NaN)
                        + " \t" + Util.e5.format(f.weight));
                System.err.println("Written " + fileName);
            }
        }

        public void writeGains(String path) throws IOException {
            String fileName = path + name + "-gains.dat";
            try(PrintWriter out = new PrintWriter(new FileOutputStream(fileName))) {
                for(DeshimaChannel c : channels) out.println(c.idx + "\t" + Util.f5.format(c.frequency) + "\t" + Util.e5.format(gain[c.idx]) + " \t"
                        + Util.e5.format(nonlinear[c.idx]) + "\t" + Util.e5.format(c.weight));

                System.err.println("Written " + fileName);
            }
        }
    }

    /**
     * Covariance matric derived from the unmodeled residuals in the DESHIMA scan dataset
     * 
     * @author Attila Kovacs
     */
    public class Covariance {
        private double[][] M, w;

        /**
         * Imnstntiate a new covariance matrix from the current state of the scan dataset
         * 
         */
        public Covariance() {
            M = new double[channels.size()][channels.size()];
            w = new double[channels.size()][channels.size()];
            calc();
        }

        private void calc() {
            DeshimaChannel[] sortedChannel = getSortedChannels();

            IntStream.range(0, sortedChannel.length).parallel().forEach(i -> {
                for(int j = i + 1; j < sortedChannel.length; j++) {
                    int i1 = sortedChannel[i].idx;
                    int i2 = sortedChannel[j].idx;

                    if(!channels.get(i1).isValid) continue;
                    if(!channels.get(i2).isValid) continue;

                    for(DeshimaFrame frame : frames) if(frame.isValid && frame.dataFlag[i1] == 0 && frame.dataFlag[i2] == 0) {
                        M[i][j] += frame.weight * frame.data[i1] * frame.data[i2];
                        w[i][j] += frame.weight;
                    }
                }

                for(int j = i + 1; j < sortedChannel.length; j++) {
                    M[i][j] *= Math.sqrt(sortedChannel[i].weight * sortedChannel[j].weight) / w[i][j];
                    M[j][i] = M[i][j];
                }
            });
        }

        /**
         * Writes the covariance into the designated FITS file.
         * 
         * @param filename
         *                     The FITS file name / path. If the name does not include a '.fits' extension, then '.fits' will be added automatically
         * 
         * @throws Exception
         *                       If there was an error writing the covariance matrix to the designated FITS file.
         */
        public void write(String filename) throws Exception {
            if(!filename.toLowerCase().endsWith(".fits")) filename += ".fits";

            try(Fits fits = new Fits()) {
                fits.addHDU(Fits.makeHDU(M));
                fits.write(filename);
            }
            System.err.println("Written " + filename);
        }
    }

    /** [Hz] Chopper frequency for setting the number of samples per chopper cycle. It does not need to be super precise. */
    private static double CHOPPER_FREQUENCY = 10.0;

    /** Subdirectory under the DESHIMA reduction tool directory, in which resource files are stored */
    public static String resourcePath = "resources";
}
