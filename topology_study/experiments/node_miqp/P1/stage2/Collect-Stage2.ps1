# One batch per destination. This process only reads the remote host.
# To recover an existing archive without SSH, supply -ExpectedSHA256 and -Destination.
[CmdletBinding(DefaultParameterSetName='Remote')]
param(
    [Parameter(Mandatory,ParameterSetName='Remote')][ValidatePattern('^[0-9.]+$')][string]$Server,
    [Parameter(Mandatory,ParameterSetName='Remote')][string]$KeyPath,
    [Parameter(Mandatory,ParameterSetName='Remote')][string]$KnownHosts,
    [Parameter(Mandatory,ParameterSetName='Local')][ValidatePattern('^[0-9a-fA-F]{64}$')][string]$ExpectedSHA256,
    [Parameter(Mandatory)][string]$Destination,
    [ValidatePattern('^P13S82to86ctl(_[0-9]+)?$')][string]$Control = 'P13S82to86ctl',
    [ValidatePattern('^P13S82to86(_[0-9]+)?$')][string]$Name = 'P13S82to86',
    [ValidateRange(1,3600)][int]$PollSeconds = 120,
    [ValidateRange(1,168)][int]$Hours = 36
)
$ErrorActionPreference = 'Stop'
$target = [IO.Path]::GetFullPath($Destination)
$null = [IO.Directory]::CreateDirectory($target)
$journal = Join-Path $target 'collector.log'
$archive = Join-Path $target "$Name.tar.gz"
$result = Join-Path $target $Name
$marker = Join-Path $target 'copied.txt'
$deadline = [DateTime]::UtcNow.AddHours($Hours)
$opt = @('-i',$KeyPath,'-o','IdentitiesOnly=yes','-o','BatchMode=yes','-o','ConnectTimeout=20',
         '-o','ServerAliveInterval=15','-o','ServerAliveCountMax=3',
         '-o',"UserKnownHostsFile=$KnownHosts",'-o','StrictHostKeyChecking=yes')
$login = "ubuntu@$Server"

function Write-TransferRecord([string]$Message) {
    [IO.File]::AppendAllText($journal, ('{0:u} {1}' -f [DateTime]::UtcNow,$Message) + [Environment]::NewLine)
}

function Save-StageRecord([string]$Path,[string]$Text) {
    $tmp = "$Path.$([Guid]::NewGuid().ToString('N')).tmp"
    [IO.File]::WriteAllText($tmp, $Text + [Environment]::NewLine)
    [IO.File]::Move($tmp, $Path)
}

function Get-StageArchiveDigest([string]$Path) {
    # Windows PowerShell 5.1 may not load Get-FileHash in a hidden process.
    $sha = [System.Security.Cryptography.SHA256]::Create()
    try {
        $stream = [IO.File]::OpenRead($Path)
        try { return [BitConverter]::ToString($sha.ComputeHash($stream)).Replace('-','').ToLowerInvariant() }
        finally { $stream.Dispose() }
    }
    finally { $sha.Dispose() }
}

function Receive-StageArchive {
    $hash = $ExpectedSHA256
    $fileName = "$Name.tar.gz"
    $pattern = '^([0-9a-fA-F]{64}) {1,2}' + [regex]::Escape($fileName) + '$'
    if ([IO.File]::Exists("$archive.sha256")) {
        $saved = [IO.File]::ReadAllText("$archive.sha256").Trim()
        if ($saved -notmatch $pattern) { throw 'Invalid saved server digest.' }
        $known = $Matches[1]
        if ($hash -and $known -ne $hash) { throw 'Expected digest conflicts with the saved server digest.' }
        $hash = $known
    }
    $remote = "cd ~/$Control && if test -s $fileName.sha256; then cat $fileName.sha256; else echo -n 'completed '; find ~/runs/$Name/jobs -name done.json | wc -l; tail -1 run.log; fi"
    while ([DateTime]::UtcNow -lt $deadline) {
        if (!$hash) {
            $status = & ssh.exe -n -T @opt $login $remote
            $rc = $LASTEXITCODE
            $msg = ($status -join ' ').Trim()
            Write-TransferRecord "SSH $rc $($msg.Substring(0,[Math]::Min(200,$msg.Length)))"
            if ($rc -eq 0 -and $msg -match $pattern) { $hash = $Matches[1] }
        }
        if ($hash) {
            if ([IO.File]::Exists($archive)) {
                if ((Get-StageArchiveDigest $archive) -ne $hash) { throw 'Existing archive SHA256 mismatch.' }
                return $hash
            }
            # An interruption after scp need not require a second connection.
            if ([IO.File]::Exists("$archive.part") -and (Get-StageArchiveDigest "$archive.part") -eq $hash) {
                [IO.File]::Move("$archive.part", $archive)
                return $hash
            }
            if ($ExpectedSHA256) { throw 'No complete local archive for offline verification.' }
            if (![IO.File]::Exists("$archive.sha256")) { Save-StageRecord "$archive.sha256" "$hash  $fileName" }
            & scp.exe -B -q @opt "$($login):$Control/$fileName" "$archive.part"
            if ($LASTEXITCODE -eq 0 -and (Get-StageArchiveDigest "$archive.part") -eq $hash) {
                [IO.File]::Move("$archive.part", $archive)
                return $hash
            }
            Write-TransferRecord 'Transfer incomplete or digest mismatch. Retrying.'
        }
        Start-Sleep -Seconds $PollSeconds
    }
    throw 'Local monitoring window elapsed. Inspect remote and local logs.'
}

function Expand-StageArchive {
    # An interrupted extraction never occupies the final path.
    $list = & tar.exe -tzf $archive
    if ($LASTEXITCODE -or !$list) { throw 'Archive listing failed.' }
    foreach ($entry in $list) {
        if (!$entry.StartsWith("$Name/") -or $entry -match '(^|/)\.\.(/|$)|[:\\]') {
            throw "Invalid archive path: $entry"
        }
    }
    $types = & tar.exe -tvzf $archive
    if ($LASTEXITCODE -or $types.Count -ne $list.Count -or ($types | Where-Object { $_ -notmatch '^[-d]' })) {
        throw 'Expected only regular files and directories.'
    }
    $tmp = Join-Path $target ("unpack-" + [Guid]::NewGuid().ToString('N'))
    $null = [IO.Directory]::CreateDirectory($tmp)
    & tar.exe -xzf $archive -C $tmp
    if ($LASTEXITCODE) { throw 'Problem extracting archive.' }
    return (Join-Path $tmp $Name)
}

function Test-StageFiles([string]$Folder) {
    $checked = @{}
    foreach ($line in [IO.File]::ReadLines((Join-Path $Folder 'SHA256SUMS'))) {
        if ($line -notmatch '^([0-9a-f]{64}) {1,2}([A-Za-z0-9_./-]+)$') { throw 'Invalid manifest.' }
        $expected = $Matches[1]
        $relative = $Matches[2]
        $path = [IO.Path]::GetFullPath((Join-Path $Folder $relative))
        if (!$path.StartsWith($Folder + '\') -or $checked.ContainsKey($relative) -or
            (Get-StageArchiveDigest $path) -ne $expected) { throw "Mismatch at $path" }
        $checked[$relative] = $true
    }
    foreach ($report in 'REPORT.md','STAGE2.md') {
        if (!$checked.ContainsKey($report) -or (Get-Item -LiteralPath (Join-Path $Folder $report)).Length -eq 0) {
            throw "Missing or empty $report"
        }
    }
    $jobs = [IO.Directory]::GetDirectories((Join-Path $Folder 'jobs'))
    if ($jobs.Length -ne 640) { throw "Expected 640 job directories, found $($jobs.Length)." }
    foreach ($job in $jobs) {
        $key = [IO.Path]::GetFileName($job)
        if ($key -cnotmatch '^(RAND-H[1-5]|RAND-F[12]|EXC1)_(A1|A2s2|A2p|N0|M1|M2s|M2p|M0)_[01]_s8[2-6]$') {
            throw "Unexpected stage 2 job: $key"
        }
        foreach ($file in 'day.jsonl','end.json','done.json') {
            if (!$checked.ContainsKey("jobs/$key/$file")) { throw "Missing checked $file for $key" }
        }
    }
    return $checked.Count
}

# Nonblocking exclusive lock prevents a relaunched collector from competing with its predecessor.
$lock = [IO.File]::Open((Join-Path $target 'collector.lock'), 'OpenOrCreate', 'ReadWrite', 'None')
try {
    Write-TransferRecord "Collecting $Name."
    $hash = Receive-StageArchive
    Write-TransferRecord "Archive SHA256 verified $hash"
    $folder = if ([IO.Directory]::Exists($result)) { $result } else { Expand-StageArchive }
    $exitStatus = [IO.File]::ReadAllText((Join-Path $folder 'exit.status')).Trim()
    if ($exitStatus -notmatch '^\d+$') { throw 'Invalid exit status.' }
    $checked = 0
    if ($exitStatus -eq '0') { $checked = Test-StageFiles $folder }
    # An unsuccessful server run is preserved for diagnosis, never marked successful.
    if ($folder -ne $result) { [IO.Directory]::Move($folder, $result) }
    $note = "name=$Name exit=$exitStatus archive_sha256=$hash file_hashes_checked=$checked"
    if ([IO.File]::Exists($marker)) {
        if ([IO.File]::ReadAllText($marker).Trim() -ne $note) { throw 'Existing local record differs.' }
    }
    else { Save-StageRecord $marker $note }
    Write-TransferRecord $note
}
catch {
    Write-TransferRecord "ERROR $($_.Exception.Message)"
    throw
}
finally { $lock.Dispose() }
exit ([int]$exitStatus)
