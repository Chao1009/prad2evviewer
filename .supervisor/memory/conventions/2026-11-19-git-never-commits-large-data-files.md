---
domain: process
summary: Git never commits or pushes *.npz, *.pkl, *.root, *.zip, caches, output/ or any file above about 5 MiB; these patterns live in the root .gitignore.
affects: [.gitignore]
verified: 2026-11-19
source: user 2026-11-19
supersedes:
---
Git never commits or pushes npz, pkl, root and zip files, cache directories, output/ or any file above about 5 MiB; the patterns are kept in the root .gitignore block "large data / caches". Large regenerable outputs (for example the exotic summary PDF) are rebuilt from their scripts, not committed.
Why: the user's standing instruction; large binaries bloat the repository and are reproducible from the scripts.
