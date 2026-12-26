param(
    [ValidateSet("normalize", "chunks", "build-demo", "serve-demo", "fill-templates", "merge-templates", "acceptance-demo")]
    [string]$Step = "build-demo",
    [string]$Python = "python",
    [int]$ChunkSize = 5000,
    [string]$BindHost = "127.0.0.1",
    [int]$Port = 8765
)

$ProjectRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$PipelineRoot = Join-Path $ProjectRoot "wgs_phase1_pipeline"
$DataRoot = Join-Path $ProjectRoot "data"
$OutputsRoot = Join-Path $ProjectRoot "outputs"

function Invoke-Phase1Python {
    param(
        [string]$Script,
        [string[]]$Arguments
    )

    $scriptPath = Join-Path $PipelineRoot $Script
    & $Python $scriptPath @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "Step failed: $Script"
    }
}

switch ($Step) {
    "normalize" {
        Invoke-Phase1Python `
            -Script "parse_and_normalize_10010.py" `
            -Arguments @(
                "--input", (Join-Path $DataRoot "10010_report.json"),
                "--output-dir", (Join-Path $OutputsRoot "stage1_normalized")
            )
    }
    "chunks" {
        Invoke-Phase1Python `
            -Script "build_chunks.py" `
            -Arguments @(
                "--input", (Join-Path $OutputsRoot "stage1_normalized\variants.jsonl"),
                "--output-dir", (Join-Path $OutputsRoot "stage2_chunks"),
                "--chunk-size", "$ChunkSize"
            )
    }
    "build-demo" {
        Invoke-Phase1Python `
            -Script "build_evidence_demo.py" `
            -Arguments @()
    }
    "fill-templates" {
        Invoke-Phase1Python `
            -Script "build_template_fill_packets.py" `
            -Arguments @(
                "--knowledge-base-manifest", (Join-Path $OutputsRoot "knowledge_bases_validated_all\knowledge_base_manifest.json"),
                "--evidence-dir", (Join-Path $OutputsRoot "trait_evidence_validated_all"),
                "--output-dir", (Join-Path $OutputsRoot "template_fill_packets_validated_all")
            )
    }
    "merge-templates" {
        Invoke-Phase1Python `
            -Script "build_template_merge_summary.py" `
            -Arguments @(
                "--fill-manifest", (Join-Path $OutputsRoot "template_fill_packets_validated_all\template_fill_manifest.json"),
                "--rules-json", (Join-Path $PipelineRoot "config\report_level_rules.json"),
                "--output-dir", (Join-Path $OutputsRoot "template_merge_summary_validated_all")
            )
    }
    "serve-demo" {
        Invoke-Phase1Python `
            -Script "run_evidence_demo.py" `
            -Arguments @(
                "--demo-dir", (Join-Path $OutputsRoot "demo"),
                "--host", $BindHost,
                "--port", "$Port"
            )
    }
    "acceptance-demo" {
        Invoke-Phase1Python `
            -Script "run_10010_acceptance_demo.py" `
            -Arguments @()
    }
}
