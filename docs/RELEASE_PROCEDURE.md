# Release Procedure / リリース手順

## Version Scheme

`MAJOR.MINOR.PATCH` (Semantic Versioning)

- **MAJOR**: Breaking changes to pipeline output format or CLI interface
- **MINOR**: New features (new analysis modules, new GUI features)
- **PATCH**: Bug fixes, documentation updates

---

## Pre-release Checklist

### 1. Code Quality

- [ ] All CI jobs pass (Bash, Python, GUI, a11y, benchmark, E2E, Docker, ShellCheck, Nextflow lint)
- [ ] Coverage thresholds met (Python >= 50%, GUI >= 40%)
- [ ] diff-cover >= 80% on new code (PR-only check)
- [ ] No ShellCheck errors at `-S error` level
- [ ] Nextflow stub-run completes without errors

### 2. Testing

- [ ] Unit tests: `python -m pytest scripts/tests/ -v`
- [ ] GUI tests: `QT_QPA_PLATFORM=offscreen python -m pytest scripts/tests/test_gui.py -v`
- [ ] Accessibility tests: `QT_QPA_PLATFORM=offscreen python -m pytest scripts/tests/test_accessibility.py -v`
- [ ] Nextflow utils tests: `python -m pytest scripts/tests/test_nextflow_utils.py -v`
- [ ] Bash tests: `bash scripts/tests/run_tests.sh`
- [ ] E2E tests: `bash scripts/tests/test_e2e.sh`

### 3. Benchmark Validation

- [ ] Run hap.py against GIAB HG001 truth set v4.2.1
- [ ] SNV F1 >= 0.993
- [ ] InDel F1 >= 0.950
- [ ] Results documented in `scripts/benchmark/results/`

### 4. Documentation

- [ ] `docs/reproducibility.md` updated with any new tool versions
- [ ] `docs/BENCHMARK_GUIDE.md` current
- [ ] `docs/CLINICAL_DISCLAIMER.md` reviewed
- [ ] `docs/wcag_conformance_report.md` updated for new UI elements
- [ ] `CHANGELOG.md` updated with all changes

### 5. Container Images

- [ ] All container SHA256 digests verified in `nextflow/conf/containers.config`
- [ ] Docker build succeeds: `docker build -t ngs-pipeline:vX.Y.Z .`
- [ ] Container entrypoint test passes

---

## Release Steps

### 1. Update Version Numbers

```bash
# nextflow.config
sed -i "s/version         = '.*'/version         = 'X.Y.Z'/" nextflow/nextflow.config

# Pipeline scripts
# Update version string in run_trio_pipeline_v6_optimized.sh
# Update version string in run_singleton_pipeline_v6_optimized.sh

# docs/CLINICAL_DISCLAIMER.md
# Update "Product: NGS Pipeline vX.Y"
```

### 2. Create CHANGELOG Entry

```markdown
## [X.Y.Z] - YYYY-MM-DD

### Added
- ...

### Changed
- ...

### Fixed
- ...
```

### 3. Run Full Test Suite

```bash
# All tests
set +u && conda activate vep115
QT_QPA_PLATFORM=offscreen python -m pytest scripts/tests/ -v --tb=short
bash scripts/tests/run_tests.sh
bash scripts/tests/test_e2e.sh
```

### 4. Tag and Release

```bash
git add -A
git commit -m "Release vX.Y.Z"
git tag -a vX.Y.Z -m "Release vX.Y.Z - description"
git push origin main --tags
```

### 5. Post-release

- [ ] Verify CI passes on the tagged commit
- [ ] Update `develop` branch if applicable
- [ ] Notify users of the new release

---

## Hotfix Procedure

For critical fixes that cannot wait for the next regular release:

1. Branch from the tagged release: `git checkout -b hotfix/vX.Y.Z+1 vX.Y.Z`
2. Apply the fix
3. Run the minimum test suite (unit + E2E)
4. Tag as `vX.Y.Z+1`
5. Merge back to `main` and `develop`

---

## Container Update Procedure

When updating a container image:

1. Pull the new image: `docker pull <image>:<new_tag>`
2. Get the digest: `docker inspect --format='{{index .RepoDigests 0}}' <image>:<new_tag>`
3. Update `nextflow/conf/containers.config` with the new SHA256
4. Update `nextflow/conf/docker.config` and `singularity.config`
5. Update `docs/reproducibility.md` tool version matrix
6. Run the benchmark suite to verify no regression
