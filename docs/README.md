# Documentation

| File | What it answers |
| --- | --- |
| [topology.md](topology.md) | What is in the repository, and how do the parts depend on each other? |
| [usage.md](usage.md) | How do I build it, run it and read the output? |
| [architecture.md](architecture.md) | Where is the design going, how much of it exists, and what is missing? |
| [plans.md](plans.md) | How large are the full datasets, what would running them take, and in what order do we build? |
| [science.md](science.md) | What does each method compute, how was it checked, and where does it stop being valid? |
| [microlensing.md](microlensing.md) | How are microlensing events told apart from flares, and how often does it go wrong? |

Benchmark and validation tables stay in the [main README](../README.md), next to the commands that
reproduce them.

Each claim about the code carries one of three labels:

* **On main**: merged.
* **In review**: written and pushed, not merged.
* **Planned**: does not exist.

Status was last checked on 29 December 2026. When a pull request merges, update the stage table in
[architecture.md](architecture.md#what-exists).
