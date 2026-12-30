import math

# Makes the job lists for the v3.3 calibration samples: 50k photons and 50k charged pions
# Each line is one job: jobnum sample slice pmin pmax thmin thmax nevents seed

# slice: [pmin, pmax, events per job]
slices = {
    "0_50":      [0.5, 50, 100],
    "50_250":    [50, 250, 100],
    "250_1000":  [250, 1000, 50],
    "1000_5000": [1000, 5000, 10]
}

# sample: [thmin, thmax, events per slice]
samples = {
    "photonGun": [10, 170, 12500],
    "pionGun":   [10, 170, 12500]
}

test_events = 5
test_lines = []
first_seed = 1000000

for s in slices:

    pmin, pmax, events_per_job = slices[s]
    lines = []

    for name in samples:

        thmin, thmax, total_events = samples[name]
        n_jobs = math.ceil(total_events / events_per_job)

        for job in range(n_jobs):
            seed = first_seed + job
            lines.append(f"{job} {name} {s} {pmin} {pmax} {thmin} {thmax} {events_per_job} {seed}")

        # One short test job per sample and slice
        test_lines.append(f"test {name} {s} {pmin} {pmax} {thmin} {thmax} {test_events} {first_seed + 9999}")

        # Every sample gets its own block of seeds
        first_seed += 10000

    with open(f"jobs_{s}.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"jobs_{s}.txt: {len(lines)} jobs, {events_per_job} events each")

with open("jobs_test.txt", "w") as f:
    f.write("\n".join(test_lines) + "\n")
print(f"jobs_test.txt: {len(test_lines)} jobs, {test_events} events each")
