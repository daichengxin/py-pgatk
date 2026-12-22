use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;
use std::time::Duration;

use anyhow::{anyhow, bail, Result};
use pgatk_core::logging;

const REMAINING_DOWNLOAD_TRIES: usize = 4;

/// Download `url` to `file_name`, mirroring `pgatk.toolbox.general.download_file`.
///
/// Existing files are reused. `ftp://` is only mapped to HTTPS for the public
/// Ensembl hosts, which publish the same tree over HTTPS; other FTP URLs fail
/// explicitly instead of being silently rewritten.
pub fn download_file(
    url: &str,
    file_name: &str,
    progress_prefix: &str,
    force: bool,
) -> Option<String> {
    download_file_verified(url, file_name, progress_prefix, force, None)
}

/// Download `url` and optionally verify the finished file against an MD5.
///
/// Partial `.part` files are removed on every failed attempt, and transient
/// failures are retried with exponential backoff.
pub fn download_file_verified(
    url: &str,
    file_name: &str,
    progress_prefix: &str,
    force: bool,
    expected_md5: Option<&str>,
) -> Option<String> {
    if !force && Path::new(file_name).is_file() {
        return Some(file_name.to_string());
    }
    let scheme = url.split(':').next().unwrap_or("");
    if !matches!(scheme, "http" | "https" | "ftp") {
        logging::error(&format!(
            "Unsupported URL scheme: {scheme}. Only http://, https://, ftp:// are allowed for security reasons."
        ));
        return None;
    }
    let fetch_url = if scheme == "ftp" {
        if url.starts_with("ftp://ftp.ensembl.org/")
            || url.starts_with("ftp://ftp.ensemblgenomes.org/")
        {
            logging::info(&format!("Using the Ensembl HTTPS mirror for FTP URL {url}"));
            url.replacen("ftp://", "https://", 1)
        } else {
            logging::error(&format!(
                "FTP URL is not supported by the HTTP client: {url}. Use an https:// URL or an Ensembl HTTPS mirror."
            ));
            return None;
        }
    } else {
        url.to_string()
    };

    let mut last_error = String::new();
    for attempt in 0..REMAINING_DOWNLOAD_TRIES {
        match try_download(&fetch_url, file_name, progress_prefix, expected_md5) {
            Ok(()) => return Some(file_name.to_string()),
            Err(err) => {
                last_error = err.to_string();
                logging::error(&format!(
                    "Error downloading -- Incorrect URL or file not found: {url} on trial no: {}",
                    attempt + 1
                ));
                logging::error(&format!("Error code: {err}"));
                if attempt + 1 < REMAINING_DOWNLOAD_TRIES {
                    let delay = Duration::from_millis(100 * (1u64 << attempt));
                    std::thread::sleep(delay);
                }
            }
        }
    }
    logging::error(&format!("download failed: {last_error}"));
    None
}

fn md5_file(path: &Path) -> Result<String> {
    use md5::{Digest, Md5};
    let mut file = File::open(path)?;
    let mut hasher = Md5::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(hex::encode(hasher.finalize()))
}

fn try_download(
    url: &str,
    file_name: &str,
    progress_prefix: &str,
    expected_md5: Option<&str>,
) -> Result<()> {
    let part = format!("{file_name}.part");
    let result = (|| -> Result<()> {
        let response = crate::commands::http::download_agent().get(url).call()?;
        if response.status() != 200 {
            bail!("HTTP {}", response.status());
        }
        let total_size: u64 = response
            .header("content-length")
            .and_then(|v| v.parse().ok())
            .unwrap_or(0);
        let mut reader = response.into_reader();
        // Download into a sidecar file and rename only on completion, so an
        // interrupted transfer never looks like a finished download.
        let mut out = File::create(&part).map_err(|e| anyhow!("cannot create {part}: {e}"))?;
        let mut buf = vec![0u8; 64 * 1024];
        let mut downloaded: u64 = 0;
        let mut last_pct: i64 = -1;
        loop {
            let n = reader.read(&mut buf)?;
            if n == 0 {
                break;
            }
            out.write_all(&buf[..n])?;
            downloaded += n as u64;
            if total_size > 0 {
                let pct = downloaded
                    .saturating_mul(100)
                    .checked_div(total_size)
                    .unwrap_or(0)
                    .min(100) as i64;
                if pct >= last_pct + 10 {
                    last_pct = pct - pct % 10;
                    logging::info(&format!(
                        "{}{}% ({} / {} MB)",
                        if progress_prefix.is_empty() {
                            String::new()
                        } else {
                            format!("{progress_prefix} ")
                        },
                        last_pct,
                        downloaded / (1024 * 1024),
                        total_size / (1024 * 1024)
                    ));
                }
            } else if downloaded.is_multiple_of(100 * 1024 * 1024) && downloaded > 0 {
                logging::info(&format!(
                    "{}{} MB downloaded ...",
                    if progress_prefix.is_empty() {
                        String::new()
                    } else {
                        format!("{progress_prefix} ")
                    },
                    downloaded / (1024 * 1024)
                ));
            }
        }
        out.flush()?;
        drop(out);
        if let Some(expected) = expected_md5 {
            let expected = expected.trim().to_ascii_lowercase();
            let actual = md5_file(Path::new(&part))?;
            if actual != expected {
                bail!("checksum mismatch for {file_name}: expected {expected}, got {actual}");
            }
        }
        std::fs::rename(&part, file_name)
            .map_err(|e| anyhow!("cannot publish {file_name}: {e}"))?;
        Ok(())
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&part);
    }
    result
}

/// Fetch a checksum text file (small HTTP GET). Ensembl FTP URLs use the
/// public HTTPS mirror, matching `download_file_verified`.
pub fn fetch_checksum_text(url: &str) -> Result<String> {
    let fetch_url = if url.starts_with("ftp://ftp.ensembl.org/")
        || url.starts_with("ftp://ftp.ensemblgenomes.org/")
    {
        url.replacen("ftp://", "https://", 1)
    } else {
        url.to_string()
    };
    let response = crate::commands::http::api_agent()
        .get(&fetch_url)
        .timeout(Duration::from_secs(30))
        .call()?;
    if response.status() != 200 {
        bail!("HTTP {}", response.status());
    }
    Ok(response.into_string()?)
}

fn is_md5_hex(text: &str) -> bool {
    text.len() == 32 && text.bytes().all(|b| b.is_ascii_hexdigit())
}

/// Parse GNU `md5sum` (`hash  file`), BSD `MD5 (file) = hash`, or bare-hash
/// checksum files into a filename -> lowercase MD5 map.
pub fn parse_checksum_lines(text: &str) -> HashMap<String, String> {
    let mut map = HashMap::new();
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut parsed: Option<(String, String)> = None;
        if let Some(rest) = line.strip_prefix("MD5 (") {
            if let Some((name, hash)) = rest.split_once(") = ") {
                parsed = Some((name.trim().to_string(), hash.trim().to_string()));
            }
        } else {
            let mut parts = line.split_whitespace();
            if let (Some(hash), Some(name)) = (parts.next(), parts.next()) {
                let name = name.trim_start_matches('*').to_string();
                parsed = Some((name, hash.to_string()));
            }
        }
        if let Some((name, hash)) = parsed {
            let hash = hash.to_ascii_lowercase();
            if !is_md5_hex(&hash) {
                continue;
            }
            let base = name.rsplit('/').next().unwrap_or(&name).to_string();
            map.entry(name).or_insert_with(|| hash.clone());
            map.entry(base).or_insert(hash);
        }
    }
    map
}

/// Fetch the first available checksum index (e.g. Ensembl `CHECKSUMS`, NCBI
/// `md5checksums.txt`) and parse it. Missing indexes return an empty map.
pub fn fetch_checksum_map(urls: &[String]) -> HashMap<String, String> {
    for url in urls {
        match fetch_checksum_text(url) {
            Ok(text) => {
                let map = parse_checksum_lines(&text);
                if !map.is_empty() {
                    return map;
                }
            }
            Err(err) => logging::debug(&format!("checksum index unavailable at {url}: {err}")),
        }
    }
    HashMap::new()
}

/// Fetch a per-file `.md5` sidecar if present.
pub fn fetch_sidecar_md5(url: &str, file_name: &str) -> Option<String> {
    let text = fetch_checksum_text(&format!("{url}.md5")).ok()?;
    let map = parse_checksum_lines(&text);
    if let Some(hash) = map.get(file_name) {
        return Some(hash.clone());
    }
    let trimmed = text.trim().to_ascii_lowercase();
    is_md5_hex(&trimmed).then_some(trimmed)
}
