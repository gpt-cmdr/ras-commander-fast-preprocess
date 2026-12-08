//! Report the binary64 result of each legacy decimal token on standard input.
use ras_commander_fast_preprocess_hdf::hec702_text_double as legacy;
use std::io::{self, BufRead, Write};
fn main() -> io::Result<()> {
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let line = line?;
        match legacy::parse_hec702_f64(&line) {
            Ok(x) => writeln!(stdout, "{:016x}", x.to_bits())?,
            Err(legacy::TextDoubleError::Overflow) => writeln!(stdout, "overflow")?,
            Err(legacy::TextDoubleError::Syntax) => writeln!(stdout, "syntax")?,
        }
    }
    stdout.flush()
}
