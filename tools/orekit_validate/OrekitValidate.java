// Independent Orekit numerical propagation reference for orbit-rev validation.
// Uses ESA Orekit 12.1.2 + Hipparchus 3.1 + orekit-data.
// Input CSV columns: norad,name,epoch_unix_s,rx_km,ry_km,rz_km,vx_km_s,vy_km_s,vz_km_s
// Usage: java -cp ... OrekitValidate <orekit-data-dir> <initial_states.csv> <out.json>

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.bodies.OneAxisEllipsoid;
import org.orekit.data.DataContext;
import org.orekit.data.DirectoryCrawler;
import org.orekit.forces.drag.DragForce;
import org.orekit.forces.drag.IsotropicDrag;
import org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel;
import org.orekit.forces.gravity.ThirdBodyAttraction;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.forces.gravity.potential.NormalizedSphericalHarmonicsProvider;
import org.orekit.forces.radiation.IsotropicRadiationSingleCoefficient;
import org.orekit.forces.radiation.SolarRadiationPressure;
import org.orekit.frames.Frame;
import org.orekit.frames.FramesFactory;
import org.orekit.models.earth.atmosphere.NRLMSISE00;
import org.orekit.models.earth.atmosphere.NRLMSISE00InputParameters;
import org.orekit.models.earth.atmosphere.SimpleExponentialAtmosphere;
import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.orbits.OrbitType;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeScale;
import org.orekit.time.TimeScalesFactory;
import org.orekit.utils.IERSConventions;
import org.orekit.utils.PVCoordinates;

public class OrekitValidate {

    static class Sat {
        String norad;
        String name;
        double epochUnix;
        double[] r = new double[3];
        double[] v = new double[3];
    }

    static final double MASS_KG = 50.0;
    static final double AREA_M2 = 1.0;
    static final double CD = 2.2;
    static final double CR = 1.2;
    static final double RHO0 = 1.0e-12;
    static final double H0 = 0.0;
    static final double HSCALE = 50000.0;
    static final double R_EARTH = 6378137.0;

    static List<Sat> readCsv(String path) throws Exception {
        List<Sat> out = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(path))) {
            String line;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty() || line.startsWith("#")) continue;
                String[] t = line.split(",");
                if (t.length < 9) continue;
                Sat s = new Sat();
                s.norad = t[0];
                s.name = t[1];
                s.epochUnix = Double.parseDouble(t[2]);
                for (int i = 0; i < 3; i++) s.r[i] = Double.parseDouble(t[3 + i]);
                for (int i = 0; i < 3; i++) s.v[i] = Double.parseDouble(t[6 + i]);
                out.add(s);
            }
        }
        return out;
    }

    static AbsoluteDate epochDate(double unixSeconds, TimeScale utc) {
        return new AbsoluteDate(2000, 1, 1, 0, 0, 0, utc).shiftedBy(unixSeconds - 946684800.0);
    }

    static SpacecraftState initialState(Sat s, AbsoluteDate epoch, Frame inertial, double mu) {
        PVCoordinates pv = new PVCoordinates(
                new Vector3D(s.r[0] * 1000.0, s.r[1] * 1000.0, s.r[2] * 1000.0),
                new Vector3D(s.v[0] * 1000.0, s.v[1] * 1000.0, s.v[2] * 1000.0));
        return new SpacecraftState(new CartesianOrbit(pv, inertial, epoch, mu), MASS_KG);
    }

    // caseName: nodrag | simple_exp | nrlmsise00
    static NumericalPropagator buildPropagator(String caseName, Sat s,
                                               Frame inertial, Frame itrf,
                                               OneAxisEllipsoid earth,
                                               NormalizedSphericalHarmonicsProvider gravity,
                                               NRLMSISE00InputParameters msisParams) throws Exception {
        AbsoluteDate epoch = epochDate(s.epochUnix, TimeScalesFactory.getUTC());
        DormandPrince853Integrator integ = new DormandPrince853Integrator(0.005, 60.0, 1.0e-12, 1.0e-12);
        NumericalPropagator prop = new NumericalPropagator(integ);
        prop.setOrbitType(OrbitType.CARTESIAN);
        prop.setInitialState(initialState(s, epoch, inertial, gravity.getMu()));

        prop.addForceModel(new HolmesFeatherstoneAttractionModel(itrf, gravity));
        prop.addForceModel(new ThirdBodyAttraction(CelestialBodyFactory.getSun()));
        prop.addForceModel(new ThirdBodyAttraction(CelestialBodyFactory.getMoon()));
        prop.addForceModel(new SolarRadiationPressure(
                CelestialBodyFactory.getSun(), earth,
                new IsotropicRadiationSingleCoefficient(AREA_M2, CR)));

        if ("simple_exp".equals(caseName)) {
            SimpleExponentialAtmosphere atm = new SimpleExponentialAtmosphere(earth, RHO0, H0, HSCALE);
            prop.addForceModel(new DragForce(atm, new IsotropicDrag(AREA_M2, CD)));
        } else if ("nrlmsise00".equals(caseName)) {
            NRLMSISE00 atm = new NRLMSISE00(msisParams, CelestialBodyFactory.getSun(), earth);
            prop.addForceModel(new DragForce(atm, new IsotropicDrag(AREA_M2, CD)));
        }
        return prop;
    }

    static String vec(double[] a) {
        return String.format(Locale.US, "[%.12f, %.12f, %.12f]", a[0], a[1], a[2]);
    }

    public static void main(String[] args) throws Exception {
        if (args.length < 3) {
            System.err.println("usage: OrekitValidate <orekit-data-dir> <states.csv> <out.json>");
            System.exit(2);
        }
        File dataDir = new File(args[0]);
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(dataDir));
        List<Sat> sats = readCsv(args[1]);

        Frame inertial = FramesFactory.getEME2000();
        Frame itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, true);
        OneAxisEllipsoid earth = new OneAxisEllipsoid(R_EARTH, 0.0, itrf);
        NormalizedSphericalHarmonicsProvider gravity = GravityFieldFactory.getNormalizedProvider(36, 36);
        NRLMSISE00InputParameters msisParams = new CssiSpaceWeatherData("SpaceWeather-All-v1.2.txt");

        String[] cases = {"nodrag", "simple_exp", "nrlmsise00"};
        double[] hours = {6.0, 24.0};

        StringBuilder sb = new StringBuilder();
        sb.append("{\n");
        sb.append("  \"generator\": \"ESA Orekit 12.1.2 + Hipparchus 3.1\",\n");
        sb.append("  \"frame\": \"EME2000 (GCRF-aligned, IERS 2010 Earth orientation)\",\n");
        sb.append("  \"gravity_model\": \"EGM96 fully normalized, degree/order 36 (orekit-data Potential/egm96_to36.txt)\",\n");
        sb.append(String.format(Locale.US,
                "  \"spacecraft\": {\"mass_kg\": %.6f, \"area_m2\": %.6f, \"cd\": %.6f, \"cr\": %.6f, \"area_over_mass_m2_kg\": %.6f},\n",
                MASS_KG, AREA_M2, CD, CR, AREA_M2 / MASS_KG));
        sb.append("  \"third_body\": \"Sun + Moon (Orekit DE440 ephemerides)\",\n");
        sb.append("  \"srp\": \"SolarRadiationPressure, IsotropicRadiationSingleCoefficient, cylindrical+penumbra eclipse from Earth shape\",\n");
        sb.append("  \"simple_exponential_atmosphere\": {\"rho0_kg_m3\": 1.0e-12, \"h0_m\": 0.0, \"reference_radius_m\": 6378137.0, \"scale_height_m\": 50000.0, \"co_rotating\": true},\n");
        sb.append("  \"nrlmsise00\": \"NRLMSISE00 with CSSI SpaceWeather-All-v1.2.txt, all switches on, UT1 IERS2010\",\n");
        sb.append("  \"integrator\": \"DormandPrince853 minStep 0.005 s maxStep 60 s absTol 1e-12 relTol 1e-12\",\n");
        sb.append("  \"target_hours\": [6.0, 24.0],\n");
        sb.append("  \"cases\": [\n");

        for (int ci = 0; ci < cases.length; ci++) {
            String caseName = cases[ci];
            sb.append("    {\n");
            sb.append("      \"name\": \"").append(caseName).append("\",\n");
            sb.append("      \"drag\": ").append(!"nodrag".equals(caseName)).append(",\n");
            sb.append("      \"satellites\": [\n");
            for (int si = 0; si < sats.size(); si++) {
                Sat s = sats.get(si);
                AbsoluteDate epoch = epochDate(s.epochUnix, TimeScalesFactory.getUTC());
                NumericalPropagator prop = buildPropagator(caseName, s, inertial, itrf, earth, gravity, msisParams);
                sb.append("        {\n");
                sb.append("          \"norad\": \"").append(s.norad).append("\",\n");
                sb.append("          \"name\": \"").append(s.name.replace("\"", "\\\"")).append("\",\n");
                sb.append(String.format(Locale.US, "          \"epoch_unix_s\": %.6f,\n", s.epochUnix));
                sb.append("          \"states\": [\n");
                for (int hi = 0; hi < hours.length; hi++) {
                    prop.resetInitialState(initialState(s, epoch, inertial, gravity.getMu()));
                    SpacecraftState st = prop.propagate(epoch.shiftedBy(hours[hi] * 3600.0));
                    PVCoordinates pv = st.getPVCoordinates(inertial);
                    Vector3D p = pv.getPosition();
                    Vector3D v = pv.getVelocity();
                    double[] rr = {p.getX() / 1000.0, p.getY() / 1000.0, p.getZ() / 1000.0};
                    double[] vv = {v.getX() / 1000.0, v.getY() / 1000.0, v.getZ() / 1000.0};
                    sb.append(String.format(Locale.US,
                            "            {\"hours\": %.1f, \"r_km\": %s, \"v_km_s\": %s}%s\n",
                            hours[hi], vec(rr), vec(vv), hi + 1 < hours.length ? "," : ""));
                }
                sb.append("          ]\n");
                sb.append("        }").append(si + 1 < sats.size() ? "," : "").append("\n");
            }
            sb.append("      ]\n");
            sb.append("    }").append(ci + 1 < cases.length ? "," : "").append("\n");
        }
        sb.append("  ]\n");
        sb.append("}\n");

        try (PrintWriter out = new PrintWriter(args[2])) {
            out.print(sb.toString());
        }
        System.out.println("Orekit validation reference written: cases=" + cases.length
                + " satellites=" + sats.size() + " states=" + (cases.length * sats.size() * hours.length));
    }
}
