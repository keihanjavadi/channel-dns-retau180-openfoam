#!/bin/bash
# Kaggle session driver for the smooth-channel DNS (OpenFOAM 14, Re_tau ~ 180).
# Prepared by Mana for Keihan Javadi, 18 Dec 2026.
#
#   bash run_session.sh [hours]        (default 11)
#
# Each session: finds OpenFOAM and the newest saved state among the notebook inputs
# (or starts fresh), runs the solver until the run ends or the time budget is used,
# makes OpenFOAM write a clean restart, runs the validation, and packs everything
# into /kaggle/working/channel_state.tar for the next session.
HOURS=${1:-11}
NP=4
OUT=/kaggle/working
TMP=/tmp/mana
mkdir -p "$OUT/results" "$TMP"
START=$(date +%s)
DEADLINE=$(awk -v s="$START" -v h="$HOURS" 'BEGIN{printf "%d", s + h*3600}')
log() { echo "[$(date -u '+%Y-%m-%d %H:%M') UTC] $*" | tee -a "$OUT/session_log.txt"; }
die() { log "STOP: $*"; exit 1; }
latest_time() { ls "$1/processor0" 2>/dev/null | grep -E '^[0-9.e+-]+$' | sort -g | tail -1; }

log "Session started; time budget ${HOURS} h; $(nproc) CPUs; $(free -g | awk '/Mem/{print $2}') GB RAM"

# ---- 1. OpenFOAM bundle
ENVSH=$(find /kaggle/input -maxdepth 7 -path '*of14/env.sh' 2>/dev/null | head -1)
if [ -n "$ENVSH" ]; then
    rm -rf "$TMP/of14"; cp -r "$(dirname "$ENVSH")" "$TMP/of14"
else
    TGZ=$(find /kaggle/input -maxdepth 7 -name 'of14_bundle.tar.gz' 2>/dev/null | head -1)
    [ -n "$TGZ" ] || die "OpenFOAM bundle not found. Add the dataset with of14_bundle.tar.gz as an input."
    rm -rf "$TMP/of14"; tar xzf "$TGZ" -C "$TMP"
fi
chmod -R a+rX "$TMP/of14"
chmod a+x "$TMP"/of14/bin/* "$TMP"/of14/usr/bin/* "$TMP"/of14/openfoam14/platforms/*/bin/* "$TMP"/of14/openfoam14/bin/* 2>/dev/null
source "$TMP/of14/env.sh" > "$TMP/env.log" 2>&1
command -v foamRun > /dev/null || { cat "$TMP/env.log"; die "OpenFOAM did not load"; }
log "OpenFOAM 14 loaded from the bundle"

# ---- 2. newest saved state, or a fresh case
BEST=""; BESTT=-1
while IFS= read -r info; do
    t=$(awk -F= '/^latest_time=/{print $2}' "$info")
    [ -n "$t" ] || continue
    if awk -v a="$t" -v b="$BESTT" 'BEGIN{exit !(a>b)}'; then BEST=$info; BESTT=$t; fi
done < <(find /kaggle/input -maxdepth 7 -name state_info.txt 2>/dev/null)

rm -rf "$TMP/channel"
if [ -n "$BEST" ]; then
    D=$(dirname "$BEST")
    if [ -f "$D/channel_state.tar" ]; then
        log "Continuing from saved state at t = $BESTT ($D)"
        tar xf "$D/channel_state.tar" -C "$TMP" || die "could not unpack $D/channel_state.tar"
    elif [ -d "$D/channel/processor0" ]; then
        log "Continuing from saved state at t = $BESTT ($D, unpacked)"
        cp -r "$D/channel" "$TMP/channel"
    else
        die "found $BEST but no channel_state.tar next to it"
    fi
else
    CASE=$(find /kaggle/input -maxdepth 7 -name 'channel_case.tar.gz' 2>/dev/null | head -1)
    if [ -n "$CASE" ]; then
        tar xzf "$CASE" -C "$TMP"
    else
        CD=$(find /kaggle/input -maxdepth 7 -path '*channel/Allrun' 2>/dev/null | head -1)
        [ -n "$CD" ] || die "neither a saved state nor channel_case.tar.gz was found among the inputs"
        cp -r "$(dirname "$CD")" "$TMP/channel"
    fi
    log "No saved state found: starting a fresh run (mesh is built first, about 5 minutes)"
fi
chmod -R u+rwX "$TMP/channel"; chmod a+x "$TMP/channel/Allrun"
cd "$TMP/channel" || die "no case directory"
foamDictionary -entry stopAt -set endTime system/controlDict > /dev/null
ENDT=$(foamDictionary -entry endTime -value system/controlDict)
T0=$(latest_time "$PWD"); T0=${T0:-0}
if awk -v a="$T0" -v b="$ENDT" 'BEGIN{exit !(a>=b)}'; then
    log "The run already reached t = $T0 (end time $ENDT); only validating and packing"
else
    # ---- 3. watchdog: progress notes, then a clean stop before the session limit
    (
        last=$(date +%s)
        while true; do
            sleep 60
            now=$(date +%s)
            if [ "$now" -ge "$DEADLINE" ]; then
                foamDictionary -entry stopAt -set writeNow system/controlDict > /dev/null
                log "Time budget used: asked OpenFOAM to write a restart and stop"
                break
            fi
            if [ $((now - last)) -ge 1800 ]; then
                last=$now
                tnow=$(grep -a '^Time = ' log.foamRun 2>/dev/null | tail -1 | sed 's/Time = //; s/s$//')
                pg=$(grep -a 'pressure gradient' log.foamRun 2>/dev/null | tail -1 | sed 's/.*pressure gradient = //')
                [ -n "$tnow" ] && log "progress: t = $tnow of $ENDT, pressure gradient $pg (laminar 0.00107, turbulent about 0.004)"
            fi
        done
    ) &
    WATCH=$!
    log "Solver running on $NP cores from t = $T0 (end time $ENDT)"
    ./Allrun $NP > "$TMP/allrun.out" 2>&1
    RC=$?
    kill $WATCH 2>/dev/null
    foamDictionary -entry stopAt -set endTime system/controlDict > /dev/null
    [ $RC -eq 0 ] || { tail -30 log.Allrun log.foamRun > "$OUT/results/error_tail.txt" 2>/dev/null; log "Solver exited with code $RC; see results/error_tail.txt"; }
fi

# ---- 4. summary, validation, packing
T1=$(latest_time "$PWD"); T1=${T1:-0}
WALL=$(( $(date +%s) - START ))
rm -f "$OUT/results/pressure_gradient_history.txt"
python3 - "$T0" "$T1" "$WALL" "$ENDT" "$OUT/results/pressure_gradient_history.txt" << 'EOF' | tee -a "$OUT/session_log.txt"
import sys, re
t0, t1, wall, endt = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
txt = open('log.foamRun', errors='ignore').read()
times = [float(x) for x in re.findall(r'^Time = ([0-9.eE+-]+)s', txt, re.M)]
clock = [float(x) for x in re.findall(r'ClockTime = ([0-9.eE+-]+) s', txt)]
pg = re.findall(r'pressure gradient = ([0-9.eE+-]+)', txt)
print(f"Saved restart time: t = {t1:g} of {endt:g} (this session started at t = {t0:g})")
if len(clock) > 200:
    sps = (clock[-1] - clock[-201]) / 200
    left = max(endt - t1, 0) / 0.01 * sps / 3600
    print(f"Speed: {sps:.2f} s per time step; remaining {left:.1f} h, about {left/11:.1f} more sessions of 11 h")
if pg: print(f"Pressure gradient now: {float(pg[-1]):.5f} (laminar 0.00107; turbulent about 0.0041)")
pairs, cur = [], None
for line in txt.splitlines():
    if line.startswith('Time = '): cur = line[7:].rstrip('s')
    elif 'pressure gradient =' in line and cur is not None:
        pairs.append((cur, line.rsplit('=', 1)[1].strip())); cur = None
with open(sys.argv[5], 'a') as f:
    for i, (a, b) in enumerate(pairs):
        if i % 50 == 0: f.write(f"{a} {b}\n")
EOF
if [ -d postProcessing/layerAverage ] && awk -v a="$T1" 'BEGIN{exit !(a>310)}'; then
    python3 tools/validate.py --tstart 300 > "$TMP/validate.out" 2>&1 && cp validation/* "$OUT/results/" && log "Validation written to results/ (report.txt, validation.png)" || { cp "$TMP/validate.out" "$OUT/results/"; log "Validation not possible yet (see results/validate.out)"; }
else
    log "Validation starts once averaging has begun (t > 300)"
fi
cp log.Allrun "$OUT/results/" 2>/dev/null
rm -rf "$OUT/channel_state.tar"
tar cf "$OUT/channel_state.tar" -C "$TMP" channel || die "packing failed"
printf 'latest_time=%s\nend_time=%s\nsaved=%s\n' "$T1" "$ENDT" "$(date -u '+%Y-%m-%d %H:%M UTC')" > "$OUT/state_info.txt"
log "Packed state ($(du -h "$OUT/channel_state.tar" | cut -f1)) into channel_state.tar. Session done after $((WALL/60)) min."
if awk -v a="$T1" -v b="$ENDT" 'BEGIN{exit !(a>=b)}'; then
    log "THE RUN IS COMPLETE. Download results/ (report.txt, validation.png) and channel_state.tar."
else
    log "Next: start another session with this notebook's latest output added as an input."
fi
