# HANTOL STR1

Developed by **HongSun Sim (심홍선)**

HANTOL (한톨) is a lossless compressor tuned for the [Large Text Compression Benchmark](https://mattmahoney.net/dc/text.html). This Windows x64 release runs offline. It accepts the exact enwik8 and enwik9 files, plus their first 1,000,000 bytes for a quick test.

**[Download the encoder](https://github.com/sim-red-line/HANTOL/releases/download/STR1/HANTOL-STR1-encoder-win64.zip)** · **[Download the decoder](https://github.com/sim-red-line/HANTOL/releases/download/STR1/HANTOL-STR1-decoder-exe.zip)** · [Official test data](https://mattmahoney.net/dc/textdata.html)

The binaries are free to download and test. Use a Windows x64 machine with x86-64-v3 support, including AVX2. No account, external dictionary, model download or network connection is required to run them.

## Research verification

**[Information Gain and the Cost of Acceptance Under Local Differential Privacy](verification/README.md)**

Reproduce the mathematical checks, two finite counterexamples, and the figure, or replay the recorded STR1 coding experiment. The [verification package](verification/) runs offline with Python 3.11 or later. It is independent of the benchmark commands below.

## Measured sizes

| Item | Bytes |
| --- | ---: |
| enwik9 input | 1,000,000,000 |
| enwik9.tol | 142,297,435 |
| Standalone decoder ZIP | 143,692 |
| **enwik9 plus decoder ZIP** | **142,441,127** |
| enwik8.tol, reported separately | 17,466,344 |

These are author measurements. The [benchmark rules](https://www.mattmahoney.net/dc/textrules.html) count the compressed enwik9 file and the decoder ZIP. The encoder and the enwik8 result do not contribute to that total.

## Reproduce the result

Download both ZIP files and the original corpus. Extract the two executables into an empty directory alongside the **uncompressed** file named `enwik9`. Open PowerShell in that directory. Both programs require a new output path and refuse to overwrite an existing file.

```powershell
.\HANTOL.exe pack .\enwik9 .\enwik9.tol
if ($LASTEXITCODE) { throw "Compression failed" }
.\Restore.exe unpack .\enwik9.tol .\enwik9.restored --threads 2
if ($LASTEXITCODE) { throw "Decompression failed" }
Get-Item .\enwik9.tol | Select-Object Length
Get-FileHash .\enwik9, .\enwik9.restored, .\enwik9.tol -Algorithm SHA256
```

For enwik8, substitute `enwik8` for `enwik9` in these commands. The encoder selects the profile by input size and SHA-256. The decoder reads its settings from the archive. Input filenames are arbitrary.

### Quick test

With enwik9 in the same directory, run the following PowerShell commands to test the codec on a short prefix before the full run. This test uses level 18.

```powershell
$stream = [IO.File]::OpenRead((Resolve-Path .\enwik9).Path)
try {
    $output = [IO.File]::Open((Join-Path $PWD 'prefix.bin'), 'CreateNew', 'Write')
    try {
        $reader = [IO.BinaryReader]::new($stream)
        $buffer = $reader.ReadBytes(1000000)
        $output.Write($buffer, 0, $buffer.Length)
    } finally { $output.Dispose() }
} finally { $stream.Dispose() }
.\HANTOL.exe pack .\prefix.bin .\prefix.tol
if ($LASTEXITCODE) { throw "Compression failed" }
.\Restore.exe unpack .\prefix.tol .\prefix.out --threads 2
if ($LASTEXITCODE) { throw "Decompression failed" }
if ((Get-FileHash .\prefix.bin).Hash -ne (Get-FileHash .\prefix.out).Hash) { throw "Mismatch" }
Get-Item .\prefix.tol | Select-Object Length
```

Expected size for this prefix is 229,261 bytes.

## Method and test conditions

STR1 reversibly transforms page order, XML metadata, repeated line templates and words. It then combines context mixing, suffix prediction and an online neural predictor with range coding. The enwik9 profile uses two blocks, level 25 and the selected `cal0` predictor. The archive stores its reconstruction data, including the 148-byte predictor description.

On an Intel Core Ultra 9 386H with 32 GiB of RAM running Windows 11 Home x64, the standalone decoder restored enwik9 in 3,815.561 seconds with other work running. We compared all 1,000,000 output bytes with the original. The reference encoding experiment used multiple stages and shared intermediate predictions across six candidates. The downloadable encoder applies the selected profile directly. Its full enwik9 runtime and peak memory have not been measured separately.

## SHA-256

| File | SHA-256 |
| --- | --- |
| enwik9 and restored output | `159b85351e5f76e60cbe32e04c677847a9ecba3adc79addab6f4c6c7aa3744bc` |
| enwik9.tol | `2ea14c555be575db04ba8f949e6f439c750a730643527dbf18d59722fe6b69e5` |
| enwik8.tol | `82ba0ecd7878ddaf158106d28aa63c0838ab9baed694ac3b3d8444ff3e1b3b3a` |
| HANTOL-STR1-encoder-win64.zip | `90e6060840688870f3062cb96950603b75b8fbf448471e524bcca857cb0b2670` |
| HANTOL-STR1-decoder-exe.zip | `7fd8ee4b1667e667e19a164b66a68f0d87dd3e658f2fb2b863b60f200c479296` |
