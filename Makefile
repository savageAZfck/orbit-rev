SHELL := /bin/bash
ROOT := $(CURDIR)
COYOTE ?= $(HOME)/coyote-apple/target/release/coyote-apple
FFMPEG ?= $(shell command -v ffmpeg 2>/dev/null)
ifeq ($(strip $(FFMPEG)),)
FFMPEG := $(firstword $(wildcard $(HOME)/Library/*/*/lib/*/site-packages/imageio_ffmpeg/binaries/ffmpeg-*))
endif

.PHONY: all build gen fonts demo demo_hq prove prove_orbit prove_debris_rewind prove_orbit_revtrain \
        prove_enc_conjunction prove_constellation_mesh prove_ane_latency prove_verilog \
        prove_demo prove_demo_hq prove_quantization_bounds prove_operational \
        build_ops audit_bundle verify_audit clean

all: prove

build:
	mkdir -p build artifacts/ane artifacts/verilog artifacts/logs artifacts/certs
	rustc -O tools/gen_orbit.rs -o build/gen_orbit
	rustc -O tools/orbit_udp.rs -o build/orbit_udp
	rustc -O tools/orbit_witness.rs -o build/orbit_witness
	rustc -O demo/render.rs -o build/render
	rustc -O --edition 2021 demo/render_hq.rs -o build/render_hq
	cd tools/ane_orbit && cargo build --release --offline
	cd tools/verilog_export && cargo build --release --offline
	chmod +x tests/*.sh

build_ops: build
	rustc -O --edition 2021 tools/hifi_orbit.rs -o build/hifi_orbit
	rustc -O --edition 2021 tools/fmm_catalog.rs -o build/fmm_catalog
	rustc -O --edition 2021 tools/crash_model.rs -o build/crash_model

gen: build
	./build/gen_orbit "$(ROOT)" > /dev/null

fonts:
	@if [ ! -f demo/fonts/display.bin ] || [ ! -f demo/fonts/medium.bin ] || [ ! -f demo/fonts/mono.bin ]; then \
		swift demo/gen_font_atlas.swift demo/fonts; \
	fi

demo: build
	mkdir -p demo
	FFMPEG="$(FFMPEG)" ./build/render demo/orbit_rev_showcase.mp4
	@if [ -n "$(FFMPEG)" ]; then FFMPEG="$(FFMPEG)" bash tests/prove_demo.sh; else echo "ffmpeg not found; set FFMPEG"; exit 1; fi

demo_hq: build fonts
	mkdir -p demo
	FFMPEG="$(FFMPEG)" ./build/render_hq demo/orbit_rev_showcase_4k60.mp4
	@if [ -n "$(FFMPEG)" ]; then FFMPEG="$(FFMPEG)" bash tests/prove_demo_hq.sh; else echo "ffmpeg not found; set FFMPEG"; exit 1; fi

prove_orbit: build
	COYOTE="$(COYOTE)" bash tests/prove_orbit.sh

prove_debris_rewind: build
	COYOTE="$(COYOTE)" bash tests/prove_debris_rewind.sh

prove_orbit_revtrain: build
	COYOTE="$(COYOTE)" bash tests/prove_orbit_revtrain.sh

prove_enc_conjunction: build
	COYOTE="$(COYOTE)" bash tests/prove_enc_conjunction.sh

prove_constellation_mesh: build
	COYOTE="$(COYOTE)" bash tests/prove_constellation_mesh.sh

prove_ane_latency: build
	COYOTE="$(COYOTE)" bash tests/prove_ane_latency.sh

prove_verilog: build
	COYOTE="$(COYOTE)" bash tests/prove_verilog.sh

prove_demo: build
	COYOTE="$(COYOTE)" bash tests/prove_demo.sh

prove_demo_hq: build
	COYOTE="$(COYOTE)" bash tests/prove_demo_hq.sh

prove_quantization_bounds: build
	COYOTE="$(COYOTE)" bash tests/prove_quantization_bounds.sh

audit_bundle: build prove
	bash tests/make_audit_bundle.sh

verify_audit: build
	bash tests/verify_audit.sh

prove_operational: build_ops
	bash tests/prove_operational.sh

prove: prove_orbit prove_debris_rewind prove_orbit_revtrain prove_enc_conjunction prove_constellation_mesh prove_ane_latency prove_verilog prove_quantization_bounds prove_operational prove_demo_hq demo
	@echo "ALL ORBIT-REV HARNESSES PASS"

clean:
	rm -rf build artifacts
