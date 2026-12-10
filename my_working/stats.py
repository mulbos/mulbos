import json

with open("/home/cuonglevan/mulbos/my_working/parsed_summary.json") as f:
    d = json.load(f)
jobs = d["jobs"]
print("Total jobs:", len(jobs))
print("All status ok:", sum(1 for j in jobs if j["status"] == "ok"))
print("All xs found:", sum(1 for j in jobs if j["xs_val"] != "NOT_FOUND"))
print("n_nan > 0:", [(j["IDp"], j["IDc"], j["proc"], j["n_nan"]) for j in jobs if j["n_nan"] > 0])
print("n_bad > 0:", [(j["IDp"], j["IDc"], j["proc"], j["n_bad"]) for j in jobs if j["n_bad"] > 0])
print("n_gram > 0:", [(j["IDp"], j["IDc"], j["proc"], j["n_gram"]) for j in jobs if j["n_gram"] > 0])
print("Top 10 slowest runs:", sorted([(j["run_time"], j["IDp"], j["IDc"], j["proc"]) for j in jobs], reverse=True)[:10])
