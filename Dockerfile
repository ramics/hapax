# syntax=docker/dockerfile:1.7
#
# The image IS the install.
#
# WHY THIS FILE EXISTS. The science stages are deliberately kept as byte-identical child
# processes under experiments/, so the installed package has to be told where a checkout
# is (HAPAX_REPO; see src/hapax/cli.py). That is right for provenance — a stage's hash is
# its identity — and wrong for `pip install hapax`, which leaves a user with a command
# that refuses until they clone the repo as well. The resolution is not to undo it: the
# unit of delivery is this image, which carries the checkout, the pinned external
# binaries and the installed package together. Then the provenance rule and the product
# shape stop fighting, and `hapax run` is one command on any machine with a container
# runtime and nothing else.
#
# WHAT IT DOES NOT CARRY. The reference databases. A run consults SILVA, four Kraken2
# indexes, two protein indexes and Pfam — tens of gigabytes — and they are supplied at run
# time as a read-only mount, not baked in. `hapax fetch-db` stages them and records what
# it fetched.
#
# WHAT IT DOES NOT CHANGE. No pin moves here. Every version comes from environment.yml,
# requirements.txt and TOOLS.md, which this file installs and does not edit; moving a pin
# is a provenance change and forces a re-run of what it describes (CLAUDE.md). The two
# versions this file introduces are its own base images, which no committed number
# depends on, and they are pinned anyway so that two builds of one commit agree.
#
# BUILD, from a checkout:
#
#   docker build -t hapax:dev .
#
# From an exported tree with no .git in it, the commit has to be stated, because a run
# writes it into every manifest and the provenance modules refuse rather than guessing:
#
#   docker build --build-arg HAPAX_GIT_SHA=<commit> -t hapax:dev .
#
# RUN, with the databases and the reads mounted and a directory for the output:
#
#   docker run --rm -v /srv/hapax-dbs:/dbs:ro -v $PWD/work:/work hapax:dev \
#       run --config /work/run.toml /work/R1.fastq.gz /work/R2.fastq.gz --out /work/out
#
# The entry point is `hapax`, so the arguments above are the tool's own. To run anything
# else in the environment, override it with the activation script the base image provides:
#
#   docker run --rm --entrypoint /usr/local/bin/_entrypoint.sh hapax:dev python -m pytest

# ---------------------------------------------------------------------------------------
# Stage 1: the k-mer counter.
#
# The linkage and census stages drive two Rust binaries out of experiments/kmer_coverage
# and refuse rather than running without them. They are build artefacts of this repo
# rather than external tools, which is why they are not in TOOLS.md and why they are
# built here instead of fetched. Built in a stage of its own so that the finished image
# carries the two binaries and not a Rust toolchain.
#
# The toolchain version is pinned for reproducibility, not because a number depends on
# it: the end-to-end CI job builds the same crate with whatever cargo the runner image
# has, so pinning here is strictly tighter than what the repo already relies on.
FROM rust:1.91-slim-trixie AS counter

WORKDIR /build
COPY experiments/kmer_coverage/Cargo.toml experiments/kmer_coverage/Cargo.lock ./
COPY experiments/kmer_coverage/src ./src
# Release, not debug: CLAUDE.md requires benchmark numbers to come from release builds,
# and these binaries read a whole library.
RUN cargo build --release --locked && \
    test -x target/release/kmer_coverage && test -x target/release/census

# ---------------------------------------------------------------------------------------
# Stage 2: the tool.
#
# micromamba rather than a plain Debian with apt packages, because environment.yml is
# already the declared install (PLAN.md 4: `conda env create -f environment.yml && pip
# install .`) and the end-to-end CI job solves that same file with micromamba. One
# solver, one file, two places that use it — rather than a second list of versions here,
# which is the defect this repo has had in roughly twenty scripts.
FROM mambaorg/micromamba:2.3.2-ubuntu24.04

# The commit this image was built from, as a FALLBACK.
#
# The image carries `.git`, so the commit normally comes from git in the checkout, the
# same way it does on any other machine — and so does whether the tree is dirty, which an
# environment variable cannot tell anyone. This argument is read only where git cannot
# answer, which is a build from an exported tree with no `.git` in it. Both provenance
# modules read it for exactly that case and raise rather than writing "unknown", because
# a manifest that cannot say which code ran should not be written
# (src/hapax/provenance.py, experiments/provenance.py). Whichever way it is answered, the
# build below proves it can be, so no image ships that would refuse to write a manifest.
ARG HAPAX_GIT_SHA=
ENV HAPAX_GIT_SHA=${HAPAX_GIT_SHA}

# Where the checkout lives, and what HAPAX_REPO names. Set here rather than left to the
# caller: in this image the answer is known, and a stage that shells out to a script needs
# it resolved before the first stage runs, not at the stage that needs it.
ENV HAPAX_REPO=/opt/hapax
# The base image's entry point activates whichever environment this names.
ENV ENV_NAME=hapax
# Written beside the module rather than in a home directory the service may not have.
ENV PLAYWRIGHT_BROWSERS_PATH=/opt/playwright

# --- a C toolchain, because one pinned dependency is built from source -------------
#
# `mappy==2.31` publishes no wheel for CPython 3.13, so pip compiles minimap2's sources
# for it, and the compile needs gcc. This is invisible on the GitHub runner, which has a
# toolchain already, and it is the first thing a fresh container finds: without it the
# environment solve fails on the pinned version of the library the whole nucleotide
# cascade runs through.
#
# The alternative would be to move the pin to a version with a wheel, and that is not
# this file's call to make: fifteen committed manifests record mappy 2.31, and moving the
# pin is a provenance change that forces a re-run of what it describes (CLAUDE.md). So
# the image carries a compiler instead, which costs disk and keeps the number.
#
# `git` comes along in the same layer, and not for building: it is how both provenance
# modules name the commit and say whether the tree is dirty. Without it in the image every
# manifest a run wrote would fall back to a variable that cannot know the second thing.
USER root
RUN apt-get update && \
    apt-get install -y --no-install-recommends build-essential git && \
    rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# --- the external binaries, from environment.yml -----------------------------------
#
# Copied on their own, before the checkout, so that editing a stage script does not
# re-solve the environment. environment.yml ends in `pip: -r requirements.txt`, so both
# files are needed for the solve and the Python side comes with it.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml requirements.txt /tmp/env/
RUN micromamba create -y -f /tmp/env/environment.yml && \
    micromamba clean --all --yes && \
    rm -rf /tmp/env

# --- the page renderer's browser ---------------------------------------------------
#
# The report's render check loads the written page in a real browser and reports which
# sections reached the DOM. It is the one check a file test cannot do: a section can
# resolve from its file and render nothing, which is how a production run came to publish
# a page that was largely a census of absent files. Without the module the check returns
# nothing and the build records that it did not run, so a run would look like it asserted
# more than it did (experiments/make_web.py `render_check`).
#
# node resolves a bare `require` from the SCRIPT's directory upward, and make_web.py puts
# its check script wherever node_modules is, so the module goes in the checkout root.
# Playwright and its chromium are pinned to the versions the end-to-end job installs
# (TOOLS.md).
USER root
WORKDIR /opt/hapax
RUN --mount=type=cache,target=/root/.npm \
    /usr/local/bin/_entrypoint.sh npm install --no-save --prefix /opt/hapax playwright@1.49.1 && \
    /usr/local/bin/_entrypoint.sh npx --yes playwright@1.49.1 install --with-deps chromium && \
    chown -R $MAMBA_USER:$MAMBA_USER /opt/hapax /opt/playwright

# --- the checkout ------------------------------------------------------------------
#
# ALL OF IT, and the first version of this file did not. It copied the parts a run looked
# like it needed and left out `results/`, 654 MB of per-seed row dumps, on the reasoning
# that they are the repository's published record rather than an input. The end-to-end
# fixture failed inside the image and said why: the report's Methods section is built
# from `results/web/methods.json`, a committed file the generator reads at run time, so
# the reasoning was wrong and the image was a checkout with a hole in it. The row dumps
# can be excluded later, by whoever moves them out of the working tree — the plan has
# that as optional work — and until then the image carries the checkout as the checkout
# is, because a file a stage reads is cheaper to ship than to enumerate.
#
# So the image is the checkout, `.git` included, and the consequence is worth having: the
# whole unit suite runs green inside it, the tests that check a committed number against
# the files that produced it and the two that assert what provenance does on a machine
# WITH a checkout among them. The image can therefore be shown to be a complete checkout rather
# than asserted to be one, which is what the CI job does.
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/hapax/

# The two binaries from stage 1, at the path the driver looks for them (src/hapax/driver.py).
COPY --from=counter --chown=$MAMBA_USER:$MAMBA_USER \
     /build/target/release/kmer_coverage /build/target/release/census \
     /opt/hapax/experiments/kmer_coverage/target/release/

# The working directory a run is given. Created here, owned by the run user, because a
# WORKDIR Docker creates for itself belongs to root and a run that cannot write its own
# output directory fails at the first stage rather than at the argument that named it.
RUN mkdir -p /work && chown $MAMBA_USER:$MAMBA_USER /work

USER $MAMBA_USER

# --- the package -------------------------------------------------------------------
#
# Editable, so the checkout in this image is what runs and what a stack trace names,
# rather than a copy of it in site-packages that the stage scripts beside it could drift
# from. --no-deps because environment.yml already installed requirements.txt, which is
# also where pyproject.toml reads its dependencies from; resolving them again here would
# let pip move a pinned version that the conda solve had settled. The build backend comes
# from pyproject.toml's own `requires` in an isolated environment, which is why
# setuptools is not in the solved environment and does not need to be.
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN python -m pip install --no-deps -e /opt/hapax

# The install is proved at build time, not at first run: `hapax` on PATH, the package
# importable, the two Rust binaries executable, and every external binary the pipeline
# drives answering --version. A missing tool is otherwise found by the stage that needs
# it, hours into a run.
RUN hapax --help > /dev/null && \
    python -c "import hapax, jsonschema, mappy, numpy, pyrodigal, pyhmmer"
# That a run from this image can write a manifest at all. Both provenance modules refuse
# rather than recording an unknown commit, which is correct and would otherwise be found
# at the end of the first run somebody paid for.
RUN python -c "from hapax.provenance import commit; print('commit', commit())" && \
    PYTHONPATH=/opt/hapax/experiments python -c "import provenance; print('script sha', provenance.git_sha())"
RUN set -eu; \
    for t in megahit diamond kraken2 kraken2-build minimap2 blastn makeblastdb node; do \
      command -v "$t" > /dev/null || { echo "$t is not installed; see TOOLS.md" >&2; exit 1; }; \
    done; \
    python -V; megahit --version; diamond --version; kraken2 --version; \
    minimap2 --version; node --version; \
    test -x experiments/kmer_coverage/target/release/kmer_coverage; \
    test -x experiments/kmer_coverage/target/release/census; \
    test -d /opt/hapax/node_modules/playwright

# A run writes nothing into the checkout except the render check's temporary script, so
# the working directory for a run is the mount the caller gives it. /work is a convention
# this file states rather than a path the tool knows: `--out` decides where output goes.
WORKDIR /work

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "hapax"]
CMD ["--help"]
