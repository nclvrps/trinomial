# Round 14 (tsfactor round 18): what to run, in order

This round adds:
* **A signal to the parent of a background run now reaches its workers.**
  This was your R13 step 5: under nohup, `kill -INT <pid>` to the parent did
  nothing. A second one ended the parent alone, leaving four workers running
  and `wn.lock` behind.
  * Cause: all 211 survivors fit in the socket's buffer at once, so the
    parent had handed out every one. It then waited for its workers in a
    blocking `waitpid`, which went back to waiting after a signal without
    passing it on.
  * Ctrl-C only ever worked because the terminal signals every process of
    the job.
  * `tsfactor_cpu --workers` had the same bug.
  * Now the parent passes SIGINT, SIGTERM or SIGHUP on to its workers at once
    and says so. A second SIGINT ends them all and removes the lock file.
* **`--workers auto` now keeps the block size m that its 1 GB rule used.**
  * Your R13 runs got 4 workers at m = 42, which by the budget leave ~729
    MB free; round 17 meant 3 on your card.
  * The rule had found room for the 4th worker by lowering m to 34, then
    run at 42 anyway.
  * Now it runs 4 at m = 34 (~2.7% slower per degree, ~1250 MB left).
  * `--workers 4` keeps m = 42.
* **coarse_sieve 1.1** adds two options:
  * `--probdist` writes `<out_prefix>.probdist` in your format;
  * `--cert-order poly` writes the certificate sorted by factor (degree,
    then polynomial, then s), as `sort -t' ' -k2,2n -k3,3 -k1,1n` would.
* Versions: tsfactor 1.5 (round 18), coarse_sieve 1.1. Round-17
  checkpoints resume.

## 1. Build, selftests, versions (a few minutes)

    make
    ./tsfactor_cpu --selftest | tail -1
    ./tsfactor_gpu --selftest | tail -1
    ./tsfactor_cpu --version; ./tsfactor_gpu --version

* **Expect:**
  * `SELFTEST: all PASS` twice;
  * `tsfactor_cpu 1.5 (round 18, CPU build)` and `tsfactor_gpu 1.5 (round
    18, GPU build)`.

## 2. Regression (about 15 minutes)

    make regress
    cd ../tests
    ./ts_regress.sh ../tsfactor/tsfactor_gpu
    ./ts_ckpt10.sh ../tsfactor/tsfactor_gpu ../tsfactor/tsfactor_cpu
    ./ts_lines.sh ../tsfactor/tsfactor_gpu
    ./ts_ckps.sh ../tsfactor/tsfactor_gpu ../tsfactor/tsfactor_cpu
    cd ../tsfactor

* **Expect:** every script ends in `all PASS`.
* **New in ts_lines:**
  * SIGINT (under nohup), SIGTERM and SIGHUP sent to the `--workers` parent
    alone;
  * a second SIGINT to a parent whose workers do not stop.
* If you start the suite itself under nohup, SIGHUP is ignored throughout,
  and ts_lines skips that one case and says so.

## 3. Your step 5 again: nohup, then `kill -INT` (about 10 minutes)

    rm -f wn_*.ckp[st] wn.results.txt wn.lock     # R13's leftovers
    nohup ./tsfactor_gpu 136279841 out55.survivors.txt -u 55 --range 0-6000 --out wn > wn.log 2>&1 &
    P=$!

* **Expect, at the start of `wn.log`:**
  * `workers: 4 (automatic; --workers N to choose)`;
  * `note: m=34 instead of 42 (~2.7% slower per degree), so that 4 workers
    leave 1 GB of the GPU's memory free (--workers N: the largest m that
    fits)`;
  * `GPU memory: ... leave ~1250 MB`.
* The numbers move with the tuning and your desktop's use of the card.

When `tail wn.log` shows the workers scanning (a minute or two), stop
the run:

    kill -INT $P
    wait $P; echo $?

* **Expect:**
  * within about a minute (each worker finishes its block or gcd), status
    `0`;
  * in `wn.log`:
    * `[interrupt: passed on to the 4 worker(s) still running; ...]`;
    * `worker N: interrupted` four times;
    * `interrupted (4 workers): ...`;
  * `ls wn*` shows a `.ckpt` for each survivor in progress and no
    `wn.lock`;
  * `pgrep -a tsfactor` shows nothing.

Then resume, and this time send the second SIGINT:

    nohup ./tsfactor_gpu 136279841 out55.survivors.txt -u 55 --range 0-6000 --out wn > wn2.log 2>&1 &
    P=$!
    # once wn2.log shows "Resumed s=..." for each and they are scanning:
    kill -INT $P; sleep 2; kill -INT $P
    wait $P; echo $?

* **Expect:**
  * status `130`;
  * `second interrupt: exiting now` in `wn2.log`;
  * `pgrep -a tsfactor` shows nothing, and there is no `wn.lock`.
* The last checkpoints written stand. Running the command once more
  resumes from them.
* Clean up: `rm wn_*.ckp[st] wn.results.txt`.

## 4. Optional: the same with `tsfactor_cpu --workers 2` (2 minutes)

    nohup ./tsfactor_cpu 136279841 out55.survivors.txt -u 55 --range 0-6000 --workers 2 --out wc > wc.log 2>&1 &
    P=$!; sleep 60; kill -INT $P; wait $P; echo $?

* **Expect:**
  * status `0`;
  * the "passed on to the 2 worker(s)" line and `interrupted (2 workers)`;
  * no `wc.lock`.
* Clean up: `rm wc_*.ckp[st] wc.results.txt`.

## 5. coarse_sieve 1.1 (about 20 minutes)

    cd ../../coarse_sieve/src
    make coarse_sieve gf2_dlog_selftest
    ./coarse_sieve --version
    ./coarse_sieve --selftest | tail -1
    bash ../tests/probdist_test.sh ./coarse_sieve

* **Expect:**
  * `coarse_sieve 1.1`;
  * `selftest: PASS (0 mismatches)`;
  * `probdist_test: all PASS`.

**The statistics run**, as you proposed, against your own file:

    ./coarse_sieve 999999937 2-40 x --probdist --no-cert --no-survivors
    cmp x.probdist <your earlier 999999937.probdist> && echo same

* **Expect:**
  * `same`;
  * the last lines:
    * `... survivors (no factor of degree <= 40) [survivors file suppressed ...]`;
    * `least-degree counts, degrees 2..40 -> x.probdist`.

**The polynomial order** (on an exponent of Brent's, so you can set it
beside his file):

    ./coarse_sieve 74207281 2-30 s --no-survivors
    ./coarse_sieve 74207281 2-30 p --no-survivors --cert-order poly
    LC_ALL=C sort -t' ' -k2,2n -k3,3 -k1,1n s.found.cert | cmp - p.found.cert && echo same
    xz -T0 -k s.found.cert p.found.cert; ls -l s.found.cert* p.found.cert*

* **Expect:** `same`, and `p.found.cert.xz` much smaller than
  `s.found.cert.xz`.
* The run's last line reads `... factors -> p.found.cert (ordered by
  factor)`.
* Time the second run against the first (`time ./coarse_sieve ...`). Only
  the cert writing differs: a pass over best[] per 16M lines.

## Production

* tsfactor 1.5 resumes round-17 checkpoints, so you can switch binaries
  between two runs.
* To stop a background run, `kill -INT` the PID that `$!` gave.
