//! Shows a run while it works: a screen that stays in place, or one line per event for log files.

use crate::manifest::{Counts, Entry, State};
use crate::run::{News, Observer};
use crate::words::{amount, count, duration, plural};
use crossterm::{cursor, queue, style::Print, terminal};
use std::collections::VecDeque;
use std::io::Write;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::time::{Duration, Instant};

/// One line per event.
#[derive(Default)]
pub struct Plain {
    /// Sections ended so far, and in this session.
    state: Mutex<(usize, usize)>,
}

impl Observer for Plain {
    fn tell(&self, news: News) {
        let mut s = self.state.lock().unwrap();
        match news {
            News::Start { done, todo, now } => {
                s.1 = now;
                let part = if now < todo { format!(", {now} of them now") } else { String::new() };
                eprintln!("{done} files done, {todo} to do{part}");
            }
            News::Offline { section, error, wait } => eprintln!("{section}: no connection ({error}); trying again in {wait:.0?}"),
            News::Ended(e) => {
                s.0 += 1;
                match &e.error {
                    Some(error) => eprintln!("{}: failed: {error}", e.section),
                    None => eprintln!(
                        "{}: {} stars, {} events, {} passed, {:.1} s download, {:.1} s compute ({} of {})",
                        e.section, e.counts.stars, e.counts.events, e.counts.events_passed, e.download_s, e.compute_s, s.0, s.1
                    ),
                }
            }
            News::Stop { waited, total } => eprintln!("waited {waited:.0} s of {total:.0} s for downloads"),
            News::Downloading(_) | News::Arrived(_) | News::Computing(_) => {}
        }
    }
}

/// Mean seconds between the ends of sections. A gap far longer than usual, such as a night asleep, counts only as a
/// slow section.
pub fn pace(gaps: &[f64]) -> Option<f64> {
    if gaps.len() < 3 {
        return None;
    }
    let mut sorted = gaps.to_vec();
    sorted.sort_by(f64::total_cmp);
    let most = 5.0 * sorted[sorted.len() / 2].max(1.0);
    Some(gaps.iter().map(|g| g.min(most)).sum::<f64>() / gaps.len() as f64)
}

struct Screen {
    /// Sections done, of those that this command is about.
    done: usize,
    goal: usize,
    counts: Counts,
    output: u64,
    downloading: usize,
    computing: Option<(String, Instant)>,
    offline: Option<Instant>,
    failed: Vec<String>,
    last: Instant,
    gaps: VecDeque<f64>,
    /// Lines on the screen now.
    lines: u16,
}

pub struct Live<'a> {
    title: String,
    /// Seconds per section expected before any was measured.
    guess: f64,
    stopping: &'a AtomicBool,
    state: Mutex<Screen>,
}

impl<'a> Live<'a> {
    /// `before` are the finished sections that this command is about.
    pub fn new(title: String, goal: usize, before: &[&Entry], guess: f64, stopping: &'a AtomicBool) -> Live<'a> {
        let mut counts = Counts::default();
        before.iter().for_each(|e| counts += e.counts);
        let state = Screen {
            done: before.len(),
            goal,
            counts,
            output: before.iter().map(|e| e.output_bytes()).sum(),
            downloading: 0,
            computing: None,
            offline: None,
            failed: Vec::new(),
            last: Instant::now(),
            gaps: VecDeque::new(),
            lines: 0,
        };
        Live { title, guess, stopping, state: Mutex::new(state) }
    }

    /// Redraw twice a second until `finished`.
    pub fn keep_drawing(&self, finished: &AtomicBool) {
        while !finished.load(Relaxed) {
            self.draw();
            std::thread::sleep(Duration::from_millis(500));
        }
        self.draw();
    }

    fn draw(&self) {
        let mut s = self.state.lock().unwrap();
        let width = terminal::size().map_or(80, |s| s.0).max(20) as usize - 1;
        let text = self.text(&s, width);
        let mut out = std::io::stderr().lock();
        // A terminal that went away is no reason to stop computing.
        let _ = (|| -> std::io::Result<()> {
            if s.lines > 0 {
                queue!(out, cursor::MoveToPreviousLine(s.lines))?;
            }
            queue!(out, terminal::Clear(terminal::ClearType::FromCursorDown))?;
            for l in &text {
                queue!(out, Print(l.chars().take(width).collect::<String>()), Print("\r\n"))?;
            }
            out.flush()
        })();
        s.lines = text.len() as u16;
    }

    fn text(&self, s: &Screen, width: usize) -> Vec<String> {
        let ended = s.done + s.failed.len();
        let share = if s.goal == 0 { 1.0 } else { ended as f64 / s.goal as f64 };
        let bar = width.saturating_sub(40).clamp(10, 40);
        let full = (share * bar as f64) as usize;
        let per = pace(&s.gaps.iter().copied().collect::<Vec<_>>()).unwrap_or(self.guess);
        let left = ((s.goal - ended.min(s.goal)) as f64 * per - s.last.elapsed().as_secs_f64().min(per)).max(0.0);
        let mut out = vec![
            self.title.clone(),
            String::new(),
            format!("  [{}{}] {} of {} files, {:.1}%", "#".repeat(full), ".".repeat(bar - full), count(ended as u64), count(s.goal as u64), 100.0 * share),
            String::new(),
        ];
        let mut line = |name: &str, value: String| out.push(format!("  {name:<12}{value}"));
        let doing = match (&s.offline, &s.computing) {
            (Some(since), _) => format!("no internet connection for {}. It carries on by itself", duration(since.elapsed().as_secs_f64())),
            (_, Some((id, since))) => format!("computing file {id} ({:.0} s)", since.elapsed().as_secs_f64()),
            (_, None) if s.downloading > 0 => format!("waiting for {}", plural(s.downloading as u64, "download")),
            _ => "finishing".into(),
        };
        line("Time left", format!("about {}, at {per:.0} s per file", duration(left)));
        line("Now", doing);
        line("Searched", format!("{} stars; {} events passed the filter", count(s.counts.stars), count(s.counts.events_passed)));
        line("Self-check", self_check(&s.counts));
        line("Disk", format!("{} written", amount(s.output as f64)));
        line("Problems", match s.failed.as_slice() {
            [] => "none".into(),
            [.., last] => format!("{} failed and will be tried again next time. Last: {last}", plural(s.failed.len() as u64, "file")),
        });
        out.push(String::new());
        out.push(if self.stopping.load(Relaxed) {
            "  Stopping after the current file. Ctrl-C again stops now, which is safe too.".into()
        } else {
            "  Ctrl-C to stop. The same command continues later.".into()
        });
        out
    }
}

/// How many of the hidden fake signals were found, in words.
pub fn self_check(c: &Counts) -> String {
    let share = |found: u64, all: u64| format!("{:.1}%", 100.0 * found as f64 / all as f64);
    let mut text = match (c.fake_dips, c.fake_periods) {
        (0, _) => return "no results yet".into(),
        (d, 0) => format!("{} of hidden test dips found", share(c.fake_dips_found, d)),
        (d, p) => format!("{} of hidden test dips and {} of test periods found", share(c.fake_dips_found, d), share(c.fake_periods_found, p)),
    };
    if c.fake_dips_found > 0 {
        text += &format!("; the filter wrongly rejected {} of those dips", share(c.fake_dips_rejected, c.fake_dips_found));
    }
    text
}

impl Observer for Live<'_> {
    fn tell(&self, news: News) {
        let mut s = self.state.lock().unwrap();
        match news {
            News::Start { .. } => s.last = Instant::now(),
            News::Downloading(_) => s.downloading += 1,
            News::Offline { .. } => {
                s.offline.get_or_insert_with(Instant::now);
            }
            News::Arrived(_) => {
                s.downloading = s.downloading.saturating_sub(1);
                s.offline = None;
            }
            News::Computing(id) => s.computing = Some((id.into(), Instant::now())),
            News::Ended(e) => {
                s.computing = None;
                let gap = s.last.elapsed().as_secs_f64();
                s.last = Instant::now();
                s.gaps.push_back(gap);
                if s.gaps.len() > 30 {
                    s.gaps.pop_front();
                }
                if e.state == State::Done {
                    s.done += 1;
                    s.counts += e.counts;
                    s.output += e.output_bytes();
                } else {
                    let error = e.error.as_deref().unwrap_or_default().lines().next().unwrap_or_default();
                    s.failed.push(format!("{}: {error}", e.section));
                }
            }
            News::Stop { .. } => s.computing = None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_night_asleep_does_not_spoil_the_estimate() {
        let mut gaps = vec![20.0; 20];
        assert_eq!(pace(&gaps), Some(20.0));
        gaps.push(30_000.0);
        assert!(pace(&gaps).unwrap() < 25.0);
        assert_eq!(pace(&[5.0]), None);
    }

    #[test]
    fn the_screen_fits_and_counts() {
        let stop = AtomicBool::new(false);
        let live = Live::new("Gaia".into(), 4, &[], 60.0, &stop);
        live.tell(News::Downloading("a"));
        live.tell(News::Offline { section: "a", error: "x".into(), wait: Duration::ZERO });
        let text = |l: &Live| l.text(&l.state.lock().unwrap(), 79).join("\n");
        assert!(text(&live).contains("no internet connection") && text(&live).contains("0 of 4 files"));
        assert!(text(&live).contains("about 4 minutes"), "{}", text(&live));
        live.tell(News::Arrived("a"));
        live.tell(News::Computing("a"));
        assert!(text(&live).contains("computing file a"));
    }
}
