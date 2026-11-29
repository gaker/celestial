// The sidebar: tabs with the residual plots, the histograms, the model and
// the observations, recomputed from the session after every command line.

mod actions;
mod canvas;
mod gdist;
mod model;
pub(crate) mod obs;
mod plot;
pub(crate) mod select;
pub(crate) mod views;

use ratatui::layout::Rect;
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Paragraph};
use ratatui::Frame;

use super::app::{App, Focus};
use super::draw::border_style;
use super::theme::Theme;
use crate::shell::Shell;
use obs::ObsTable;
use select::PlotFrame;
use views::Views;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tab {
    Gscat,
    G,
    Gdist,
    Model,
    Obs,
}

pub(crate) const TABS: [Tab; 5] = [Tab::Gscat, Tab::G, Tab::Gdist, Tab::Model, Tab::Obs];

// The detail line while no point is selected.
const NO_SELECTION: &str = "Arrows or a click select a point.";

// G's arguments until a G line sets them.
const DEFAULT_G: [&str; 2] = ["D", "H"];

// The tab shown, the arguments of the last G and GSCAT lines, the views of
// the session, and where the tab titles were drawn, for mouse clicks.
pub(crate) struct Sidebar {
    pub(crate) tab: Tab,
    pub(crate) g_args: Vec<String>,
    pub(crate) gscat_args: Vec<String>,
    pub(crate) views: Views,
    pub(crate) obs: ObsTable,
    // The selected observation's number, shared by the plots and the Obs
    // tab, and the selected term in the Model tab.
    pub(crate) observation: Option<usize>,
    pub(crate) term: usize,
    pub(crate) titles: Vec<(Rect, Tab)>,
    // The plot drawn last, None when the tab shows no plot.
    pub(crate) plot: Option<PlotFrame>,
}

impl Default for Sidebar {
    fn default() -> Self {
        Self {
            tab: Tab::Gscat,
            g_args: DEFAULT_G.map(String::from).to_vec(),
            gscat_args: Vec::new(),
            views: Views::default(),
            obs: ObsTable::default(),
            observation: None,
            term: 0,
            titles: Vec::new(),
            plot: None,
        }
    }
}

impl Sidebar {
    pub(crate) fn refresh(&mut self, shell: &mut Shell) {
        self.views = Views::compute(shell, &self.g_args, &self.gscat_args);
        self.term = self.term.min(self.views.terms.len().saturating_sub(1));
    }

    // Moves the Obs tab's selection by `step` rows in the sort order.
    pub(crate) fn move_observation(&mut self, step: isize) {
        let rows = self.obs.sorted(&self.views);
        let Some(last) = rows.len().checked_sub(1) else {
            return;
        };
        let at = rows
            .iter()
            .position(|r| Some(r.residuals.number) == self.observation);
        let next = match at {
            Some(at) => at.saturating_add_signed(step).min(last),
            None if step < 0 => last,
            None => 0,
        };
        self.observation = Some(rows[next].residuals.number);
    }

    // Selects the Obs tab's row at screen row `y`, if any.
    pub(crate) fn select_row(&mut self, y: u16) {
        let area = self.obs.rows;
        if y < area.y || y >= area.y + area.height {
            return;
        }
        let index = self.obs.offset + usize::from(y - area.y);
        if let Some(row) = self.obs.sorted(&self.views).get(index) {
            self.observation = Some(row.residuals.number);
        }
    }

    // Moves the Model tab's selection by `step` terms.
    pub(crate) fn move_term(&mut self, step: isize) {
        let last = self.views.terms.len().saturating_sub(1);
        self.term = self.term.saturating_add_signed(step).min(last);
    }

    // The next (1) or previous (-1) tab.
    pub(crate) fn cycle(&mut self, step: isize) {
        let index = TABS.iter().position(|t| *t == self.tab).unwrap_or(0);
        let count = TABS.len() as isize;
        let next = (index as isize + step).rem_euclid(count);
        self.tab = TABS[next as usize];
    }

    fn title(&self, tab: Tab) -> String {
        match tab {
            Tab::Gscat => match self.gscat_args.is_empty() {
                true => "GSCAT".to_string(),
                false => format!("GSCAT {}", self.gscat_args.join(" ")),
            },
            Tab::G => format!("G {}", self.g_args.join(" ")),
            Tab::Gdist => "GDIST".to_string(),
            Tab::Model => "Model".to_string(),
            Tab::Obs => "Obs".to_string(),
        }
    }
}

pub(crate) fn draw(frame: &mut Frame<'_>, app: &mut App) {
    let area = app.areas.sidebar;
    let block = Block::bordered().border_style(border_style(app, Focus::Sidebar));
    let inner = block.inner(area);
    frame.render_widget(block, area);
    if inner.height < 2 || inner.width < 4 {
        return;
    }
    draw_titles(frame, app, Rect::new(inner.x, inner.y, inner.width, 1));
    let body = Rect::new(inner.x, inner.y + 1, inner.width, inner.height - 1);
    let theme = app.theme;
    let sidebar = &mut app.sidebar;
    sidebar.plot = None;
    match sidebar.tab {
        Tab::Gscat | Tab::G => draw_plot(frame, body, sidebar, theme),
        Tab::Gdist => gdist::draw(frame, body, &sidebar.views, theme),
        Tab::Model => model::draw(frame, body, &sidebar.views, sidebar.term, theme),
        Tab::Obs => {
            let selected = sidebar.observation;
            sidebar
                .obs
                .draw(frame, body, &sidebar.views, selected, theme)
        }
    }
}

// G or GSCAT, with the selected observation's detail on the last row.
fn draw_plot(frame: &mut Frame<'_>, area: Rect, sidebar: &mut Sidebar, theme: Theme) {
    let plot_area = Rect::new(area.x, area.y, area.width, area.height.saturating_sub(1));
    let scatter = sidebar.tab == Tab::Gscat;
    let selected = sidebar.observation;
    sidebar.plot = plot::draw(frame, plot_area, &sidebar.views, scatter, selected, theme);
    if sidebar.plot.is_none() {
        return;
    }
    let detail = match sidebar.detail() {
        Some(text) => Line::raw(text),
        None => Line::styled(NO_SELECTION, theme.dim()),
    };
    let row = Rect::new(area.x, area.y + plot_area.height, area.width, 1);
    frame.render_widget(Paragraph::new(detail), row);
}

// The tab titles in a row, the shown one reversed.
fn draw_titles(frame: &mut Frame<'_>, app: &mut App, area: Rect) {
    let mut spans = Vec::new();
    let mut titles = Vec::new();
    let mut x = area.x;
    for tab in TABS {
        let title = format!(" {} ", app.sidebar.title(tab));
        let width = u16::try_from(title.chars().count()).unwrap_or(u16::MAX);
        let style = if tab == app.sidebar.tab {
            app.theme.selected()
        } else {
            app.theme.dim()
        };
        titles.push((Rect::new(x, area.y, width, 1), tab));
        x = x.saturating_add(width + 1);
        spans.push(Span::styled(title, style));
        spans.push(Span::raw(" "));
    }
    app.sidebar.titles = titles;
    frame.render_widget(Paragraph::new(Line::from(spans)), area);
}

// A notice in place of a view that could not be computed, such as before
// the first fit.
fn notice(frame: &mut Frame<'_>, area: Rect, text: &str, theme: Theme) {
    let text = Paragraph::new(text.to_string())
        .style(theme.dim())
        .wrap(ratatui::widgets::Wrap { trim: true });
    frame.render_widget(text, area);
}
