#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OREKIT_HOME="${OREKIT_HOME:-/tmp/orbit_orekit}"
JAVA="${JAVA:-$OREKIT_HOME/jre/Contents/Home/bin/java}"
ECJ="${ECJ:-$OREKIT_HOME/ecj.jar}"
OUT="${1:-$ROOT/data/orekit/orekit_ref.json}"

if [ ! -x "$JAVA" ] || [ ! -s "$OREKIT_HOME/orekit.jar" ] || [ ! -d "$OREKIT_HOME/orekit-data" ]; then
  cat <<'EOF'
Orekit runtime is not present. Setup (not committed to the repo):
  1. Download Temurin JRE 21 (macOS aarch64) and unpack to /tmp/orbit_orekit/jre:
     https://github.com/adoptium/temurin21-binaries/releases/download/jdk-21.0.13.1%2B2/OpenJDK21U-jre_aarch64_mac_hotspot_21.0.13.1_2.tar.gz
     (extract with --strip-components=1 so java is jre/Contents/Home/bin/java)
  2. Download Orekit 12.1.2 and Hipparchus 3.1 jars into /tmp/orbit_orekit/orekit.jar and /tmp/orbit_orekit/lib/:
     https://repo1.maven.org/maven2/org/orekit/orekit/12.1.2/orekit-12.1.2.jar
     https://repo1.maven.org/maven2/org/hipparchus/hipparchus-{core,geometry,ode,fitting,optim,filtering,stat}/3.1/hipparchus-*-3.1.jar
  3. Download the Eclipse compiler (needed because Temurin JRE has no javac) to /tmp/orbit_orekit/ecj.jar:
     https://repo1.maven.org/maven2/org/eclipse/jdt/ecj/3.38.0/ecj-3.38.0.jar
  4. Download orekit-data-main.zip and unpack to /tmp/orbit_orekit/orekit-data:
     https://gitlab.orekit.org/orekit/orekit-data/-/archive/main/orekit-data-main.zip
     Remove Potential/eigen-6s.gfc so GravityFieldFactory loads only our EGM96 36x36 file,
     and write Potential/egm96_to36.txt from https://www.earthbyte.org/webdav/gmt_mirror/gmtdata/cache/EGM96_to_36.txt
     with a leading "0 0 1.0 0.0 0.0 0.0" row and exactly 6 columns per row (see NOTES.md).
Then re-run this script. The committed data/orekit/orekit_ref.json lets offline checks skip Java.
EOF
  exit 1
fi

CP="$OREKIT_HOME/orekit.jar:$(ls "$OREKIT_HOME"/lib/*.jar | tr '\n' ':')"
mkdir -p "$OREKIT_HOME/build"
"$JAVA" -jar "$ECJ" -source 21 -target 21 -cp "$CP" -d "$OREKIT_HOME/build" \
  "$ROOT/tools/orekit_validate/OrekitValidate.java"

python3 - "$ROOT/data/tle/sgp4_ref.json" "$OREKIT_HOME/states.csv" <<'PY'
import csv, json, sys
d = json.load(open(sys.argv[1]))
seen = set()
with open(sys.argv[2], "w", newline="") as f:
    w = csv.writer(f)
    for c in d["cases"]:
        if c["hours"] != 0.0 or c["norad"] in seen:
            continue
        seen.add(c["norad"])
        w.writerow([c["norad"], c["name"], c["epoch_unix_s"], *c["r_km"], *c["v_km_s"]])
PY

mkdir -p "$(dirname "$OUT")"
"$JAVA" -cp "$OREKIT_HOME/build:$CP" OrekitValidate \
  "$OREKIT_HOME/orekit-data" "$OREKIT_HOME/states.csv" "$OUT"
