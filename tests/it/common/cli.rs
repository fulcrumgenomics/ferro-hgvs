//! Running the `ferro` binary from an integration test.

use std::io::Write;
use std::process::{Command, Output, Stdio};

/// Run `ferro <args>`, feeding `stdin` if given, and return the raw output.
pub fn run_ferro(args: &[&str], stdin: Option<&str>) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(args)
        .stdin(if stdin.is_some() {
            Stdio::piped()
        } else {
            Stdio::null()
        })
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn ferro");
    // Write stdin from a thread, so ferro can write its stdout while it
    // still reads stdin without either side blocking on a full pipe. A ferro
    // that exits early closes stdin: ignore that write error, so the test
    // reports ferro's status and stderr instead.
    let writer = stdin.map(|input| {
        let mut pipe = child.stdin.take().unwrap();
        let input = input.as_bytes().to_vec();
        std::thread::spawn(move || {
            let _ = pipe.write_all(&input);
        })
    });
    let output = child.wait_with_output().expect("run ferro");
    if let Some(writer) = writer {
        writer.join().expect("stdin writer");
    }
    output
}
