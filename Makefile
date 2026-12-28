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
        prove_certified_fe prove_certified_od prove_certified_fmm prove_kessler_equilibrium \
        prove_certified_avoidance prove_orbit_j2_drag prove_ane_j2 prove_malicious_screen prove_catalog_shards \
        prove_exact_dyadic prove_certified_pc_screen prove_recorded_od prove_recorded_radar prove_recorded_slr_full prove_negative_inputs check_receipts \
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
	rustc -O --edition 2021 tools/certified_fe.rs -o build/certified_fe
	rustc -O --edition 2021 tools/certified_od.rs -o build/certified_od
	rustc -O --edition 2021 tools/certified_fmm.rs -o build/certified_fmm
	rustc -O --edition 2021 tools/kessler_equilibrium.rs -o build/kessler_equilibrium
	rustc -O --edition 2021 tools/certified_avoidance.rs -o build/certified_avoidance
	rustc -O --edition 2021 tools/malicious_screen.rs -o build/malicious_screen
	rustc -O --edition 2021 tools/catalog_shards.rs -o build/catalog_shards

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

prove_certified_fe: build_ops
	bash tests/prove_certified_fe.sh

prove_certified_od: build_ops
	bash tests/prove_certified_od.sh

prove_certified_fmm: build_ops
	bash tests/prove_certified_fmm.sh

prove_kessler_equilibrium: build_ops
	bash tests/prove_kessler_equilibrium.sh

prove_certified_avoidance: build_ops
	bash tests/prove_certified_avoidance.sh

prove_orbit_j2_drag: build_ops
	COYOTE="$(COYOTE)" bash tests/prove_orbit_j2_drag.sh

prove_ane_j2: build
	bash tests/prove_ane_j2.sh

prove_malicious_screen: build_ops
	COYOTE="$(COYOTE)" bash tests/prove_malicious_screen.sh

prove_catalog_shards: build_ops
	bash tests/prove_catalog_shards.sh

prove_exact_dyadic: build
	bash tests/prove_exact_dyadic.sh

prove_certified_pc_screen: build_ops
	bash tests/prove_certified_pc_screen.sh

prove_recorded_od: build_ops
	bash tests/prove_recorded_od.sh

prove_recorded_radar: build_ops
	bash tests/prove_recorded_radar.sh

prove_recorded_slr_full: build_ops
	bash tests/prove_recorded_slr_full.sh

prove_negative_inputs: build_ops
	bash tests/prove_negative_inputs.sh

check_receipts:
	bash tests/gen_doc_receipts.sh
	bash tests/check_receipts.sh

prove: prove_orbit prove_debris_rewind prove_orbit_revtrain prove_enc_conjunction prove_constellation_mesh prove_ane_latency prove_verilog prove_quantization_bounds prove_operational prove_certified_fe prove_certified_od prove_certified_fmm prove_kessler_equilibrium prove_certified_avoidance prove_orbit_j2_drag prove_ane_j2 prove_malicious_screen prove_catalog_shards prove_exact_dyadic prove_certified_pc_screen prove_recorded_od prove_recorded_radar prove_recorded_slr_full prove_negative_inputs prove_demo_hq prove_demo
	@echo "ALL ORBIT-REV HARNESSES PASS"

clean:
	rm -rf build artifacts
