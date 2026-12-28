fn main() {
    // Python supplies the extension's symbols when importing the dylib on macOS.
    if cfg!(feature = "python") && std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        println!("cargo:rustc-cdylib-link-arg=-Wl,-undefined,dynamic_lookup");
    }
}
