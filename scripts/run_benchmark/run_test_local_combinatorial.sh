#!/bin/bash

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

echo "Running COMBINATORIAL benchmark on test data"
echo "  Make sure to run 'scripts/project/build_all_docker_containers.sh'!"

# generate a unique id
RUN_ID="combirun_$(date +%Y-%m-%d_%H-%M-%S)"
publish_dir="temp/results/${RUN_ID}"

# With combinatorial: true the full cartesian product of the selected methods is run and
# `default_methods` is ignored. The number of chains is the product of the selections
# below, so vary only a few steps at a time.
#
# This run varies normalization (2) x cell type annotation (2) = 4 chains.
# Note: no `method_parameters_yaml` is passed -- in combinatorial mode `sweep:` entries
# multiply on top of the method product at every step.
cat > /tmp/params_settings_combi.yaml << HERE
combinatorial: true
segmentation_methods:
  - custom_segmentation
transcript_assignment_methods:
  - basic_transcript_assignment
count_aggregation_methods:
  - basic_count_aggregation
qc_filtering_methods:
  - basic_qc_filter
volume_calculation_methods:
  - alpha_shapes
normalization_methods:
  - normalize_by_volume
  - normalize_by_counts
  # - spanorm
celltype_annotation_methods:
  - tacco
  - ssam
  # - moscot
  # - mapmycells
  # - tangram
  # - singler
  # - rctd
expression_correction_methods:
  - no_correction
  # - resolvi_correction
  # - split
gene_efficiency_correction_methods:
  - no_correction
  # - gene_efficiency_correction
HERE

# Write the parameters to file (input_states version, NOTE: enable `-entry auto` for this)
cat > /tmp/params_combi.yaml << HERE
input_states: resources_test/task_ist_preprocessing/**/state.yaml
rename_keys: 'input_sc:output_sc;input_sp:output_sp'
save_spatial_data: false
settings: '$(yq -o json /tmp/params_settings_combi.yaml | jq -c .)'
output_state: "state.yaml"
publish_dir: "$publish_dir"
HERE

nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -entry auto \
  -c common/nextflow_helpers/labels_ci.config \
  -params-file /tmp/params_combi.yaml

echo
echo "Results published to: ${publish_dir}"
