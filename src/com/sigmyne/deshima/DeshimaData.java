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
import java.util.List;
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
    ArrayList<Channel> channels = new ArrayList<>();

    /** The list of frames, each which contain the samples for all channels at a given time */
    ArrayList<Frame> frames = new ArrayList<>();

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

        for(Frame f : frames) if(f.isValid) {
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
     * Reads the timestream data from the specified file. Currently, it handles timestreams both in FITS format (if the fina name contains ".fits" or ".fz"
     * extnesion -- case insensitive); and the old CSV format.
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
                Channel c = new Channel();
                c.frequency = Double.parseDouble(tokens.nextToken());
                c.idx = nc++;
                channels.add(c);
            }

            System.out.println("Found " + channels.size() + " channels.");

            samplingInterval = 1.0 / 158.94571940104166;
            double t0 = Double.NaN;
            int empties = 0;

            while((line = in.readLine()) != null) {
                Frame f = new Frame();
                try {
                    f.read(line, channels);

                    if(frames.isEmpty()) {
                        if(!f.isValid) continue;
                        t0 = f.time;
                    }
                    else while(f.time > t0 + (frames.size() + 1.5) * samplingInterval) {
                        Frame blank = new Frame();
                        blank.time = t0 + frames.size() * samplingInterval;
                        blank.isValid = false;
                        blank.data = new float[channels.size()];
                        blank.weight = 0.0;
                        blank.dataFlag = new byte[channels.size()];
                        Arrays.fill(blank.dataFlag, FLAG_AWOL);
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
            Channel c = new Channel();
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
            Frame f = new Frame();

            f.time = tab.getDouble(i, timeCol);
            f.mjd = tab.getDouble(i, mjdCol);
            f.data = (float[]) tab.getArrayElementAs(i, dataCol, float.class);
            f.dataFlag = new byte[f.data.length];

            int flag = (int) tab.getLong(i, flagCol);
            f.isValid = (flag == 0);
            if(!f.isValid) Arrays.fill(f.dataFlag, FLAG_AWOL);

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
        for(Channel c : channels) empty.channels.add(c.clone());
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

        for(Frame f : frames) {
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

        for(Channel c : channels) {
            double fr = c.frequency / 300.0;
            double bp1 = bandpass.valueAt(c.frequency); // filter response at fundamental
            double bp2 = bandpass.valueAt(2.0 * c.frequency); // filter response at first harmonic

            s.gain[c.idx] = (float) (bp1 / (fr));
            s.gain[c.idx] += (float) (bp2 / (4.0 * fr * fr));
            s.gain[c.idx] /= bp1 + bp2;

            ave += s.gain[c.idx];
        }

        ave /= channels.size();
        for(Channel c : channels) s.gain[c.idx] -= ave;
    }

    public void writeChannelStream(Channel c, String filename) throws IOException {
        try(PrintWriter out = new PrintWriter(new FileOutputStream(filename))) {
            for(Frame f : frames) {
                out.println(Util.f5.format(f.time) + "\t" + (f.isValid && f.dataFlag[c.idx] == 0 ? Util.f5.format(f.data[c.idx]) : Float.NaN));
            }
        }
    }

    public float[] timestream(Channel c) {
        float[] series = new float[frames.size()];
        for(int t = 0; t < series.length; t++) {
            Frame f = frames.get(t);
            if(f.isValid && f.dataFlag[c.idx] == 0) series[t] = f.data[c.idx];
        }
        return series;
    }

    public Signal getSignal(String name, ArrayList<Channel> selection) {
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

        for(Frame f : frames) {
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

        s = new Signal("chopped-sky", channels);
        for(Frame f : frames) if(f.isValid) s.value[f.idx] = f.chop * sky.value[f.idx];
        signals.put(s.name, s);
        return s;
    }

    public Signal getADRSignal() {
        String name = "adr";
        Signal s = signals.get(name);
        if(s != null) return s;

        s = new Signal(name, channels);
        double ave = 0.0;

        for(Frame f : frames) {
            s.value[f.idx] = f.Tadr;
            ave += s.value[f.idx];
        }

        ave /= frames.size();
        for(Frame f : frames) s.value[f.idx] -= ave;

        signals.put(s.name, s);
        return s;
    }

    public Channel[] getSortedChannels() {
        Channel[] sorted = new Channel[channels.size()];
        channels.toArray(sorted);
        Arrays.sort(sorted);
        return sorted;
    }

    public void writeFFT(Channel c, int windowSize, String filename) throws IOException {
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

            for(Channel c : getSortedChannels()) out.println(c.idx + "\t" + Util.f5.format(c.frequency) + "\t" + Util.f5.format(sky.gain[c.idx]) + " \t"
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
                for(Channel c : channels) out.print(Util.e5.format(c.chopWaveform[i]) + "\t");
                out.println();
            }

            System.err.println("Written " + fileName);
        }
    }

    ArrayList<Channel> getChannelsByFrequency(double fromf, double tof) {
        ArrayList<Channel> selection = new ArrayList<>();
        for(Channel c : channels) if(c.frequency >= fromf && c.frequency < tof) selection.add(c);
        return selection;
    }

    ArrayList<Channel> getTransparentChannels() {
        // 321-332, 371-400
        ArrayList<Channel> transparent = getChannelsByFrequency(0.0, 321.0);
        transparent.addAll(getChannelsByFrequency(332.0, 371.0));
        return transparent;
    }

    void flagChannels(Collection<Channel> channels) { channels.forEach(c -> c.isValid = false); }

    void flagChannels(double fromf, double tof) { flagChannels(getChannelsByFrequency(fromf, tof)); }

    void flagNod(int state) { for(Frame f : frames) if(f.nod != state) for(int c = channels.size(); --c >= 0;) f.dataFlag[c] |= FLAG_USER; }

    void flagChop(int state) { for(Frame f : frames) if(f.chop != state) for(int c = channels.size(); --c >= 0;) f.dataFlag[c] |= FLAG_USER; }

    void clearFlags(byte flag) { for(Frame f : frames) for(int c = channels.size(); --c >= 0;) f.dataFlag[c] &= ~flag; }

    public void flagChopperTransitions() {
        int chop = frames.get(0).chop;
        for(int t = 1; t < frames.size(); t++) {
            Frame f = frames.get(t);

            if(f.chop != chop) {
                frames.get(t - 1).isValid = false;
                frames.get(t).isValid = false;
                chop = -chop;
            }
        }
    }

    void cushionInvalidFrames() {
        for(int i = 0; i < frames.size() - 1; i++) if(!frames.get(i + 1).isValid) frames.get(i).isValid = false;
        for(int i = frames.size(); --i > 0;) if(!frames.get(i - 1).isValid) frames.get(i).isValid = false;

    }

    void level() { channels.parallelStream().forEach(c -> c.level(frames)); }

    void notchFilter(int windowSize) { channels.parallelStream().forEach(c -> c.notchFilter(frames, windowSize)); }

    void levelChops(int cycles) { channels.parallelStream().forEach(c -> c.levelChops(frames, cycles)); }

    void decorrelate(String name, ArrayList<Channel> selection) {
        final Signal s = getSignal(name, selection);
        frames.parallelStream().forEach(f -> f.decorrelate(s));
    }

    void solveGains(String name) {
        Signal s = signals.get(name);
        if(s == null) throw new IllegalStateException("No signal for name '" + name + "'");
        s.selection.parallelStream().forEach(c -> c.solveGains(s, frames));
    }

    void flagGains(String name, double min, double max) {
        Signal s = signals.get(name);
        if(s == null) throw new IllegalStateException("No signal for name '" + name + "'");
        s.selection.parallelStream().forEach(c -> c.flagGain(s, min, max));
    }

    void nonlinearity(String name) {
        Signal s = signals.get(name);
        if(s == null) throw new IllegalStateException("No signal for name '" + name + "'");
        s.selection.parallelStream().forEach(c -> c.solveNonlinearity(s, frames));
    }

    void chopResponse() {
        // Solve for each side of the chopper wheel separately
        final Signal chop0 = getChopSignal(0);
        final Signal chop1 = getChopSignal(1);
        channels.parallelStream().forEach(c -> c.solveGains(chop0, frames));
        channels.parallelStream().forEach(c -> c.solveGains(chop1, frames));
    }

    void response(final Signal signal) { channels.parallelStream().forEach(c -> c.solveGains(signal, frames)); }

    void chopWaveform() {
        int samples = (int) Math.ceil(waveCycles / (samplingInterval * CHOPPER_FREQUENCY));
        channels.parallelStream().forEach(c -> c.chopWaveform(frames, waveCycles, samples));
    }

    void addSource(SourceSpectrum source) {
        final Signal sky = signals.get("sky");
        channels.parallelStream().forEach(c -> c.accumulateSource(frames, sky, source, samplingInterval));
    }

    void syncSource(SourceSpectrum source) {
        final Signal sky = signals.get("sky");
        channels.parallelStream().forEach(c -> c.syncSource(frames, sky, source, samplingInterval));
    }

    void channelWeights() {
        final Collection<Signal> sigs = signals.values();
        channels.parallelStream().forEach(c -> c.calcWeight(frames, sigs));

        double sumw = 0.0;
        int n = 0;

        for(Channel c : channels) if(c.isValid) {
            sumw += c.weight;
            n++;
        }

        net = Math.sqrt(n / sumw * samplingInterval);
    }

    void frameWeights() {
        final Collection<Signal> sigs = signals.values();
        frames.parallelStream().forEach(f -> f.calcWeight(channels, sigs));
    }

    void flagFrameWeightsBelow(double min) {
        frames.parallelStream().forEach(f -> {
            if(f.weight < min) f.weight = 0.0F;
        });
    }

    void despike(double level) { frames.parallelStream().forEach(f -> f.despike(channels, level)); }

    Frame getFirstValid() {
        for(int i = 0; i < frames.size(); i++) if(frames.get(i).isValid) return frames.get(i);
        return null;
    }

    Frame getLastValid() {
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

        Frame first = getFirstValid();
        Frame last = getLastValid();

        double az = 0.5 * (first.horizontal.azimuth() + last.horizontal.azimuth()) / Unit.deg;
        double el = 0.5 * (first.horizontal.elevation() + last.horizontal.elevation()) / Unit.deg;
        double Tamb = 0.5 * (first.Tamb + last.Tamb);
        double humidity = 0.5 * (first.humidity + last.humidity);
        double apexPWV = 0.5 * (first.apexPWV + last.apexPWV);
        double pwv = 0.5 * (first.pwv + last.pwv);

        double minutes = (frames.size() * samplingInterval) / 60.0;
        int valids = 0;
        for(Frame f : frames) if(f.isValid && f.weight > 0.0) valids++;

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
     * A DESHIMA detector channel, and its properties.
     * 
     * @author Attila Kovacs
     *
     */
    static class Channel implements Cloneable, Comparable<Channel> {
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
        public Channel clone() {
            try {
                return (Channel) super.clone();
            }
            catch(CloneNotSupportedException e) {
                return null;
            }
        }

        @Override
        public int compareTo(Channel c) {
            if(this == c) return 0;
            if(frequency == c.frequency) return 0;
            return frequency < c.frequency ? -1 : 1;
        }

        void flagGain(Signal s, double min, double max) { if(s.gain[idx] < min || s.gain[idx] > max) isValid = false; }

        void level(List<Frame> frames) {
            double sum = 0.0;
            double sumw = 0.0;

            for(Frame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
                sum += frame.weight * frame.data[idx];
                sumw += frame.weight;
            }

            if(sumw > 0.0) {
                double dLevel = sum / sumw;
                level += dLevel;
                for(Frame f : frames) f.data[idx] -= dLevel;
            }
        }

        private void levelChop(List<Frame> frames, int from, int to) {
            double sumA = 0.0, sumB = 0.0, sumwA = 0.0, sumwB = 0.0;

            // Calculate the mean level for A and B separately
            for(int t = from; t < to; t++) {
                Frame frame = frames.get(t);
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

        void levelChops(List<Frame> frames, int cycles) {
            nDrifts = 0;
            int from = 0;

            for(; from < frames.size(); from++) {
                Frame frame = frames.get(from);
                if(frame.chopCycleStart >= 0) break;
                frame.isValid = false;
            }

            while(from < frames.size()) {
                // Find end of chop cycle
                int to;
                for(to = from + 1; to < frames.size(); to++) {
                    Frame frame = frames.get(to);
                    if(frame.chopCycleStart >= 0 && frame.chopCycleStart % cycles == 0) break;
                }

                levelChop(frames, from, to);
                from = to;
                nDrifts++;
            }
        }

        void chopWaveform(List<Frame> frames, int cycles, int samples) {
            if(chopWaveform == null || samples != chopWaveform.length) chopWaveform = new double[samples];

            double[] dw = new double[samples], sumw = new double[samples];

            int lastChop = -1;

            for(int t = 0; t < frames.size(); t++) {
                Frame frame = frames.get(t);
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
                Frame frame = frames.get(t);
                if(frame.chopCycleStart > 0 && frame.chopCycleStart % cycles == 0) lastChop = t;
                if(lastChop < 0) continue;

                int i = t - lastChop;
                if(i < samples) frames.get(t).data[idx] -= dw[i];
            }
        }

        void solveGains(Signal signal, List<Frame> frames) {
            if(signal == null) return;

            double sum = 0.0, sumw = 0.0;

            for(Frame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
                double C = signal.value[frame.idx];
                double wC = frame.weight * C;
                sum += wC * frame.data[idx];
                sumw += wC * C;
            }

            if(sumw <= 0.0) return;

            double dG = sum / sumw;

            for(Frame frame : frames) {
                frame.data[idx] -= dG * signal.value[frame.idx];

                // FIXME accumulate over all frames in thread-safe way
                // signal.frameDep[frame.idx] = (float) (frame.weight * C * C / sumw);
            }

            signal.gain[idx] += (float) dG;
            signal.solvedGains[idx] = true;
        }

        void solveNonlinearity(Signal signal, List<Frame> frames) {
            if(signal == null) return;

            double sum = 0.0, sumw = 0.0;

            for(Frame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
                double C = signal.value[frame.idx];
                double C2 = C * C;
                double wC2 = frame.weight * C2;
                sum += wC2 * frame.data[idx];
                sumw += wC2 * C2;
            }

            if(sumw <= 0.0) return;

            double dNL = sum / sumw;

            for(Frame frame : frames) {
                double C = signal.value[frame.idx];
                frame.data[idx] -= dNL * C * C;
                // FIXME accumulate over all frames in thread-safe way
                // signal.nlFrameDep[frame.idx] = (float) (frame.weight / sumw);
            }

            signal.nonlinear[idx] += (float) dNL;
            signal.solvedNL[idx] = true;
        }

        void notchFilter(List<Frame> frames, int windowSize) {
            double omega0 = 2.0 * Math.PI * (8.15 / 4.0);

            for(int from = 0; from < frames.size(); from += windowSize) {
                int to = Math.min(from + windowSize, frames.size());
                double sumw = 0.0;

                double[] A = new double[4], B = new double[4];

                for(int t = from; t < to; t++) {
                    Frame frame = frames.get(t);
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
                        Frame frame = frames.get(t);
                        double phi0 = omega0 * frame.time;

                        for(int k = 0; k < A.length; k++) {
                            frame.data[idx] -= A[k] * Math.sin((k + 1) * phi0);
                            frame.data[idx] -= B[k] * Math.cos((k + 1) * phi0);
                        }
                    }
                }
            }
        }

        void calcWeight(List<Frame> frames, Collection<Signal> signals) {
            double sum = 0.0, sumfw = 0.0;
            for(Frame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
                sum += frame.weight * frame.data[idx] * frame.data[idx];
                sumfw += frame.weight;
            }

            sumfw -= nDrifts;
            for(Signal s : signals) sumfw -= s.channelDep[idx];

            if(chopWaveform != null) for(int i = 0; i < chopWaveform.length; i++) if(chopWaveform[i] != 0.0) sumfw -= 1.0;

            weight = sumfw > 0.0 ? sumfw / sum : 0.0;
        }

        private double sourceGain(Frame f, Signal sky) {
            // deviation from median on the chop waveform is +/- half the source flux
            // atmospheric transparency is (1 - eps)
            double g = 0.5 * (1.0 - eps);

            // Modulate with chop / nod
            if(f.chop < 0) g = -g;
            if(f.nod < 0) g = -g;

            if(sky == null) return g;

            // sky signal gives differential transparency variation around the mean.
            return g * (1.0 - sky.gain[idx] * sky.value[f.idx] / f.Tamb);
        }

        private void accumulateSource(List<Frame> frames, Signal sky, SourceSpectrum s, double samplingInterval) {
            if(!isValid) return;

            SourceSpectrum.Bin bin = s.getBin(frequency);

            for(Frame frame : frames) if(frame.isValid && frame.dataFlag[idx] == 0) {
                double g = sourceGain(frame, sky);
                double wg = weight * frame.weight * g;
                bin.flux += wg * frame.data[idx];
                bin.weight += wg * g;
                bin.time += samplingInterval;
            }
        }

        private void syncSource(List<Frame> frames, Signal sky, SourceSpectrum s, double samplingInterval) {
            if(!isValid) return;

            SourceSpectrum.Bin bin = s.getBin(frequency);

            for(Frame frame : frames) frame.data[idx] -= sourceGain(frame, sky) * bin.flux;
        }
    }

    /**
     * A frame holds the set of set of samples from the detector readout data at a single time / instant.
     * 
     * @author Attila Kovacs
     */
    static class Frame {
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
         * Marker for the starting frame of a chop cycle. It is 0 if the frame is not at the start of the chop cycle, otherwise it carries the serial number of
         * the chop cycle from the beginning of the data file.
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

        void read(String line, List<Channel> channels) throws IllegalStateException {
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

        void decorrelate(Signal signal, List<Channel> removeFromChannels) {
            if(!isValid) return;

            double sum = 0.0, sumw = 0.0;

            for(Channel channel : signal.selection) if(channel.isValid && dataFlag[channel.idx] == 0) {
                double G = signal.gain[channel.idx];
                double wG = channel.weight * G;
                sum += wG * data[channel.idx];
                sumw += wG * G;
            }

            if(sumw <= 0.0) return;

            double dC = sum / sumw;

            if(removeFromChannels == null) removeFromChannels = signal.selection;
            for(Channel channel : removeFromChannels) {
                data[channel.idx] -= signal.gain[channel.idx] * dC + signal.nonlinear[channel.idx] * (2.0 * signal.value[idx] + dC) * dC;
                // FIXME accumulate over all frames in thread safe way...
                // signal.channelDep[channel.idx] = (float) (channel.weight / sumw);
            }

            signal.solvedSignal[idx] = true;
            signal.value[idx] += (float) dC;
            signal.weight[idx] = (float) sumw;
        }

        void calcWeight(List<Channel> channels, Collection<Signal> signals) {
            if(!isValid) weight = 0.0;
            else {
                double chi2 = 0.0;
                int n = 0;
                for(Channel channel : channels) if(channel.isValid && dataFlag[channel.idx] == 0) {
                    chi2 += channel.weight * data[channel.idx] * data[channel.idx];
                    n++;
                }

                for(Signal signal : signals) n -= signal.frameDep[idx] + signal.nlFrameDep[idx];

                weight = n > 1 ? (n - 1) / chi2 : 0.0;
                if(weight > 1.0) weight = 1.0;
            }
        }

        void despike(List<Channel> channels, double level) {
            if(!isValid) return;

            double L2 = level * level;
            spikes = 0;

            for(Channel channel : channels) {
                dataFlag[channel.idx] &= ~FLAG_SPIKE;
                if(dataFlag[channel.idx] == 0 && (data[channel.idx] * data[channel.idx] * weight * channel.weight) > L2) {
                    dataFlag[channel.idx] |= FLAG_SPIKE;
                    spikes++;
                }
            }
        }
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
        ArrayList<Channel> selection;

        private float[] value, weight;
        private float[] gain, nonlinear;
        private float[] channelDep, frameDep, nlFrameDep;

        boolean solvedSignal[], solvedGains[], solvedNL[];

        @SuppressWarnings("unchecked")
        public Signal(String name, ArrayList<Channel> selection) {
            this.name = name;
            this.selection = (ArrayList<Channel>) selection.clone();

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

        public void printStats() {
            double sum = 0.0, sum2 = 0.0;
            int n = 0;

            for(Frame f : frames) if(f.isValid) {
                sum += value[f.idx];
                sum2 += value[f.idx] * value[f.idx];
                n++;
            }

            System.out.print(" [" + Util.f5.format(sum / n) + ":" + Util.f5.format(Math.sqrt(sum2 / n - sum / n * sum / n)) + "]");
        }

        public double dep(Channel c) {
            double dp = channelDep[c.idx];
            if(solvedGains[c.idx]) dp += 1.0;
            if(solvedNL[c.idx]) dp += 1.0;
            return dp;
        }

        public double dep(Frame f) {
            double dp = frameDep[f.idx];
            if(solvedSignal[f.idx]) dp += 1.0;
            return dp;
        }

        public void add(Signal s) { for(int t = 0; t < frames.size(); t++) value[t] += s.value[t]; }

        public void write(String path) throws IOException {
            String fileName = path + name + "-signal.dat";
            try(PrintWriter out = new PrintWriter(new FileOutputStream(fileName))) {
                for(Frame f : frames) out.println(Util.f5.format(f.time) + "\t" + Util.e5.format(f.isValid && f.weight > 0.0 ? value[f.idx] : Double.NaN)
                        + " \t" + Util.e5.format(f.weight));
                System.err.println("Written " + fileName);
            }
        }

        public void writeGains(String path) throws IOException {
            String fileName = path + name + "-gains.dat";
            try(PrintWriter out = new PrintWriter(new FileOutputStream(fileName))) {
                for(Channel c : channels) out.println(c.idx + "\t" + Util.f5.format(c.frequency) + "\t" + Util.e5.format(gain[c.idx]) + " \t"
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
            Channel[] sortedChannel = getSortedChannels();

            IntStream.range(0, sortedChannel.length).parallel().forEach(i -> {
                for(int j = i + 1; j < sortedChannel.length; j++) {
                    int i1 = sortedChannel[i].idx;
                    int i2 = sortedChannel[j].idx;

                    if(!channels.get(i1).isValid) continue;
                    if(!channels.get(i2).isValid) continue;

                    for(Frame frame : frames) if(frame.isValid && frame.dataFlag[i1] == 0 && frame.dataFlag[i2] == 0) {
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

    /** Sample flag (for <code>Frame.flag</code>) indicating missing or invalid data */
    private static byte FLAG_AWOL = 1;

    /** Sample flag (for <code>Frame.flag</code>) indicating a sample that was flagged as a spike */
    private static byte FLAG_SPIKE = 2;

    /** Sample flag (for <code>Frame.flag</code>) indicating a sample that was temporarily flagged by the user */
    private static byte FLAG_USER = 8;

    /** [Hz] Chopper frequency for setting the number of samples per chopper cycle. It does not need to be super precise. */
    private static double CHOPPER_FREQUENCY = 10.0;

    /** Subdirectory under the DESHIMA reduction tool directory, in which resource files are stored */
    public static String resourcePath = "resources";
}
