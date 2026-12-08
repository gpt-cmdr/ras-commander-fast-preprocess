# Differential test for the HEC-RAS 7.0.2 decimal converter

Generate one million invariant decimal tokens with generate.py. The
generator uses seed 0x70248 and includes random 15–17-digit values,
exact and near binary64 midpoints, signed zeros, and extreme exponents.

Compile X86Oracle.cs with the Windows .NET Framework compiler and use
/platform:x86. The executable checks the process bitness. Build the Rust
hec702_text_double example using cargo build --release -p
ras-commander-fast-preprocess-hdf --example hec702_text_double. Both
programs read one decimal token per line and emit one line per input. Use
binary stdin and stdout redirection and compare the two files byte-for-byte.
The outputs identify overflow and syntax errors explicitly and otherwise
give the 16 hexadecimal digits of the binary64 representation.

Keep the corpus, executables, and comparison outputs outside the repository.
