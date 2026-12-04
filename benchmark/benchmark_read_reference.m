function [result_file, inputs] = benchmark_read_reference(mode, reference_root)
%BENCHMARK_READ_REFERENCE Read and integrity-check an explicitly accepted set.
% An alternate root supports isolated verification; this function never writes.
if nargin < 2
    reference_root = fullfile(fileparts(mfilename('fullpath')), 'baseline');
end
manifest_file = fullfile(reference_root, 'acceptance_manifest.json');
assert(isfile(manifest_file), 'ASTRO:MissingBaseline', ...
    'Missing acceptance manifest: %s. Candidate runs do not accept references.', manifest_file);
try
    manifest = jsondecode(fileread(manifest_file));
catch failure
    error('ASTRO:InvalidReferenceManifest', 'Cannot read acceptance manifest: %s', failure.message);
end
require(isstruct(manifest) && isscalar(manifest) && ...
    all(isfield(manifest, {'schema_version', 'status', 'acceptance_record', 'modes'})), ...
    'Incomplete acceptance manifest.');
require(isequal(manifest.schema_version, '1.0') && strcmp(manifest.status, 'accepted') && ...
    ischar(manifest.acceptance_record) && ~isempty(strtrim(manifest.acceptance_record)), ...
    'Reference set is not explicitly accepted.');
require(isstruct(manifest.modes) && numel(manifest.modes) == 2 && ...
    all(isfield(manifest.modes, {'mode', 'input', 'result', 'contract', 'metadata'})) && ...
    isequal(sort({manifest.modes.mode}), {'current', 'quick'}), ...
    'Expected exactly the current and quick modes.');
require(ismember(mode, {'current', 'quick'}), 'Unknown requested mode.');
% Check the entire declared inventory, including the other mode, before use.
for k = 1:numel(manifest.modes)
    entry = manifest.modes(k);
    for role = {'input', 'result', 'contract', 'metadata'}
        checked_path(reference_root, entry.(role{1}));
    end
end
entry = manifest.modes(strcmp({manifest.modes.mode}, mode));
result_file = checked_path(reference_root, entry.result);
loaded = load(checked_path(reference_root, entry.contract), 'reference_contract');
require(isfield(loaded, 'reference_contract'), 'Missing reference_contract variable.');
c = loaded.reference_contract;
require(isstruct(c) && isscalar(c) && all(isfield(c, ...
    {'schema_version', 'mode', 'kind', 'inputs', 'provenance', 'evidence'})) && ...
    strcmp(c.schema_version, '1.0') && strcmp(c.mode, mode) && ...
    ismember(c.kind, {'supplemental_replay', 'candidate'}), 'Invalid reference contract.');
require(isstruct(c.inputs) && isscalar(c.inputs), 'Invalid contract inputs.');
reference = load(result_file);
require(isfield(reference, 'benchmark_mode') && strcmp(reference.benchmark_mode, mode), ...
    'Manifest mode disagrees with the result.');
% The historical current MAT has no production_provenance. Its separately
% reviewed replay record supplies the full inputs without rewriting that MAT.
reference.production_provenance = c.provenance;
inputs = benchmark_result_inputs(reference);
require(isequal(inputs, c.inputs), 'Contract inputs disagree with the reference/replay record.');
fixed = load(checked_path(reference_root, entry.input));
require(all(isfield(fixed, {'atomtype_', 'natomW', 'natomL', 'compositionn', 'seed_used'})) && ...
    isequal(fixed.atomtype_, reference.atomtype_) && ...
    isequal(fixed.natomW, reference.natomW) && isequal(fixed.natomL, reference.natomL) && ...
    isequal(fixed.compositionn, reference.compositionn) && isequal(fixed.seed_used, reference.seed_used) && ...
    strcmp(inputs.benchmark_input_sha256, entry.input.sha256), ...
    'Fixed input and reference contract disagree.');
end

function path = checked_path(root, artifact)
require(isstruct(artifact) && isscalar(artifact) && all(isfield(artifact, {'path', 'sha256'})) && ...
    ischar(artifact.path) && isrow(artifact.path) && ~isempty(artifact.path) && ...
    isempty(regexp(artifact.path, '(^[/\\]|:|(^|[/\\])\.\.([/\\]|$))', 'once')) && ...
    ischar(artifact.sha256) && ~isempty(regexp(artifact.sha256, '^[0-9a-f]{64}$', 'once')), ...
    'Invalid reference artifact path or digest.');
path = fullfile(root, artifact.path);
assert(isfile(path), 'ASTRO:MissingBaseline', 'Missing reference artifact: %s', path);
root = astro_resolve_path(root);
path = astro_resolve_path(path);
if ispc
    inside = startsWith(lower(path), [lower(root) filesep]);
else
    inside = startsWith(path, [root filesep]);
end
require(inside, 'Reference artifact escapes its storage directory.');
assert(strcmp(astro_sha256(path), artifact.sha256), 'ASTRO:ReferenceHashMismatch', ...
    'Reference artifact hash mismatch: %s', path);
end

function require(condition, message)
assert(condition, 'ASTRO:InvalidReferenceManifest', '%s', message);
end
