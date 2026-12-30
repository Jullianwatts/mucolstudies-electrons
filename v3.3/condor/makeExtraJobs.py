# Makes the job list for the extra calibration samples in the transition region (33-50 and 130-147 degrees)
# Each line is one job: jobnum sample slice pmin pmax thmin thmax nevents seed

# sample, slice, pmin, pmax, number of jobs
samples = [
    ["photonGunTrans", "0_50",   0.5, 50,  100],
    ["pionGunTrans",   "0_50",   0.5, 50,  100],
    ["pionGunTrans",   "50_250", 50,  250, 50]
]

# Edges match the calibration theta bins. Even jobs use the first range, odd jobs use the second
theta_ranges = [[33.03, 50.42], [129.58, 146.97]]

events_per_job = 100
first_seed = 1100000    # The first samples used 1000000-1079999
lines = []

for name, s, pmin, pmax, n_jobs in samples:

    for job in range(n_jobs):
        thmin, thmax = theta_ranges[job % 2]
        lines.append(f"{job} {name} {s} {pmin} {pmax} {thmin} {thmax} {events_per_job} {first_seed + job}")

    print(f"{name}_{s}: {n_jobs} jobs, {n_jobs*events_per_job} events")

    # Every sample gets its own block of seeds
    first_seed += 10000

with open("jobs_extra.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"jobs_extra.txt: {len(lines)} jobs")
