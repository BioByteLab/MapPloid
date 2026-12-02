// Compile the HTSlib release used by the v0.10.5 samtools validation baseline.
use std::{env, path::PathBuf, process::Command};
fn run(cmd: &mut Command) {
    let status = cmd.status().unwrap_or_else(|e| panic!("{cmd:?}: {e}"));
    assert!(status.success(), "{cmd:?} exited with {status}");
}
fn main() {
    assert_eq!(env::var("CARGO_CFG_TARGET_ARCH").unwrap(), "x86_64");
    assert_eq!(env::var("CARGO_CFG_TARGET_OS").unwrap(), "linux");
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let dir = out.join("htslib-1.24");
    let archive = std::fs::canonicalize("htslib-1.24.tar.bz2").unwrap();
    run(Command::new("tar")
        .arg("-xjf")
        .arg(archive)
        .arg("-C")
        .arg(&out));
    run(Command::new("./configure").current_dir(&dir).args([
        "--disable-libcurl",
        "--disable-bz2",
        "--disable-lzma",
        "--without-libdeflate",
        "--disable-gcs",
        "--disable-s3",
        "--disable-plugins",
    ]));
    run(Command::new("make")
        .current_dir(&dir)
        .arg(format!("-j{}", env::var("NUM_JOBS").unwrap()))
        .arg("lib-static"));
    cc::Build::new()
        .include(&dir)
        .file("wrapper.c")
        .compile("mapploid_hts_wrappers");
    println!("cargo:rustc-link-search=native={}", dir.display());
    println!("cargo:rustc-link-lib=static=hts");
    println!("cargo:rustc-link-lib=z");
    println!("cargo:rustc-link-lib=m");
    for f in ["htslib-1.24.tar.bz2", "wrapper.c", "wrapper.h"] {
        println!("cargo:rerun-if-changed={f}")
    }
}
