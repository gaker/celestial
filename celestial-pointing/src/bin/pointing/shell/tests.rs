use super::fixtures::{LIBRARY, PROBE};
use super::*;
use crate::shell_commands::SHELL_COMMANDS;
use crate::temp_dir::TempDir;

fn run(script: &str) -> (String, usize) {
    let mut out = Vec::new();
    let failures = run_script(script, &mut out).unwrap();
    (String::from_utf8(out).unwrap(), failures)
}

#[test]
fn script_runs_a_procedure_end_to_end() {
    let dir = TempDir::new("e2e");
    let data = dir.write("probe.dat", PROBE);
    let library = dir.write("lib.pro", LIBRARY);
    let script = format!("REFMODEL HS\nINPRO \"{library}\"\nCALL STEP \"{data}\"\n");
    let (output, failures) = run(&script);
    let expected = format!(
        "*REFMODEL HS
*INPRO \"{library}\"
Reading procedures from file {library} ...
The library now contains 15 lines.
*CALL STEP \"{data}\"
*ECHO ON
> ECHO ON
*LOSE
> LOSE
*INDAT {data}
> INDAT {data}
{PROBE}*USE IH ID NP CH ME MA
> USE IH ID NP CH ME MA
*MVET 99
> MVET 99

Model terms, strongest first:

  IH
  ID
  ME
  CH
| MA
| NP

Model term NP is the weakest, and has been removed.

  IH
  ID
  CH
  ME
| MA

Model term MA is now the weakest, and has been removed.

  IH
  ID
  CH
  ME

No weak terms detected.

*USE ID
> USE ID
*FIT
> FIT

       coeff       change     value    sigma

  1     IH         +0.000   +299.20    0.765
  2     ID         -0.000   -199.60    0.585
  3     CH         -0.000   +100.32    0.632
  4     ME         +0.000    -79.92    0.681

Sky RMS =   1.45
Popn SD =   2.22

Observation #2 is a very weak outlier candidate.

*ECHO OFF
*RETURN
"
    );
    assert_eq!(output, expected);
    assert_eq!(failures, 0);
}

// The graph commands draw in the terminal; GC writes the last graph as
// SVG, and fails without a graph or with an unwritable path.
#[test]
fn graphs_draw_and_gc_writes_svg() {
    let dir = TempDir::new("graphs");
    let data = dir.write("probe.dat", PROBE);
    let svg = format!("{}/graph.svg", dir.path());
    let script = format!(
        "GC P {svg}\nINDAT {data}\nUSE IH ID CH ME MA\nFIT\nG D H\nGSCAT\nGDIST\n\
             GC P {svg}\nGC B {}/missing/graph.svg\nGC C\nGC B {svg}\nGC X\n",
        dir.path()
    );
    let (output, failures) = run(&script);
    assert!(
        output.contains("\nG D H\ndD declination (arcsec)\n"),
        "{output}"
    );
    assert!(
        output.contains("\nGSCAT\ndD north-south (arcsec)\n"),
        "{output}"
    );
    assert!(
        output.contains("7 observations, 4 bins, tallest bin "),
        "{output}"
    );
    assert!(
        output.contains(&format!("Graph written to {svg}\n")),
        "{output}"
    );
    let errors: Vec<&str> = output
        .lines()
        .filter(|l| l.starts_with("Error: "))
        .collect();
    assert_eq!(errors.len(), 4, "{output}");
    assert!(errors[0].contains("no graph to write"));
    assert!(errors[1].starts_with("Error: writing graph file "));
    assert!(errors[2].contains("no graph to write"));
    assert_eq!(errors[3], "Error: GC takes C, P [<path>] or B [<path>]");
    assert_eq!(failures, 4);
    let text = std::fs::read_to_string(&svg).unwrap();
    assert!(text.starts_with("<svg"), "{text}");
    assert!(text.contains(">GDIST</text>"));
}

// An error ends the procedure and is printed; the script goes on.
#[test]
fn errors_end_procedures_but_not_scripts() {
    let dir = TempDir::new("errors");
    let library = dir.write("lib.pro", LIBRARY);
    let script = format!(
        "INPRO {library}\nECHO\n.BROKEN\nRETURN\nCALL NONE\nINPRO {}/missing.pro\nHELP X\n",
        dir.path()
    );
    let (output, failures) = run(&script);
    let lines: Vec<&str> = output.lines().collect();
    assert_eq!(
        lines[3..9],
        [
            "*ECHO",
            "*.BROKEN",
            "*FIT",
            "> FIT",
            "Error: in procedure BROKEN, at \"FIT\": no observations: run INDAT first",
            "*RETURN",
        ]
    );
    assert_eq!(lines[9], "Error: RETURN is used only in procedures");
    assert_eq!(lines[11], "Error: no procedure NONE in the library");
    assert!(lines[14].starts_with("Error: reading procedure library "));
    assert_eq!(failures, 4);
    assert!(output.contains("MVET [<n>]: "));
    assert!(output.contains("CALL <name> [<arg>...] or .<name>: "));
    assert!(output.contains("\nGC [C | P [<path>] | B [<path>]]: "));
    assert!(output.contains("\nGSCAT [E|A] [<radius>]: "));
}

#[test]
fn end_stops_the_script_and_procedures_take_arguments() {
    let dir = TempDir::new("end");
    let library = dir.write("lib.pro", "PROC SAY\nREFMODEL $1\nREFMODEL\nRETURN\n");
    let script = format!("INPRO {library}\n. say hs\nQUIT\nREFMODEL CLOSED\n");
    let (output, failures) = run(&script);
    assert!(output.ends_with("*REFMODEL\nREFMODEL HS\nno refraction constants: run REFRACT, or read an INDAT file whose run record gives a temperature and a pressure or height\n*RETURN\n*QUIT\n"), "{output}");
    assert_eq!(failures, 0);
}

#[test]
fn interactive_prompts_and_joins_continued_lines() {
    let mut source = Typed::new(&["REFMODEL \\", "HS", "", "INPRO", "end", "REFMODEL"]);
    let mut out = Vec::new();
    let failures = run_interactive(&mut source, &mut out).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "The library now contains 0 lines.\n"
    );
    assert_eq!(source.prompts, ["*", "", "*", "*", "*"]);
    assert_eq!(failures, 0);
}

// An interrupt drops the line being continued; the end of input ends
// the session. Completion sees the loaded procedures and model terms.
#[test]
fn interactive_interrupt_and_end() {
    let dir = TempDir::new("interactive");
    let library = dir.write("lib.pro", LIBRARY);
    let inpro = format!("INPRO {library}");
    let mut source = Typed::new(&["USE IH \\", "", "", "USE CH", &inpro, "FROB"]);
    source.inputs.insert(1, Input::Interrupted);
    let mut out = Vec::new();
    let failures = run_interactive(&mut source, &mut out).unwrap();
    let output = String::from_utf8(out).unwrap();
    assert!(
        output.ends_with("Error: unknown command: FROB\n\n"),
        "{output}"
    );
    assert_eq!(failures, 1);
    assert_eq!(source.prompts, ["*", "", "*", "*", "*", "*", "*", "*"]);
    let last = source.completions.last().unwrap();
    assert_eq!(last.model_terms, ["CH"]);
    assert_eq!(last.procedures, ["STEP", "BROKEN"]);
}

// Typed lines, then the end of input. Records each prompt and the
// completion state it was given.
struct Typed {
    inputs: Vec<Input>,
    prompts: Vec<String>,
    completions: Vec<Completions>,
}

impl Typed {
    fn new(lines: &[&str]) -> Self {
        Self {
            inputs: lines.iter().map(|l| Input::Line(l.to_string())).collect(),
            prompts: Vec::new(),
            completions: Vec::new(),
        }
    }
}

impl LineSource for Typed {
    fn read_line(&mut self, prompt: &str, completions: Completions) -> io::Result<Input> {
        self.prompts.push(prompt.to_string());
        self.completions.push(completions);
        Ok(if self.inputs.is_empty() {
            Input::End
        } else {
            self.inputs.remove(0)
        })
    }
}

// Every name in the table that HELP and completion read is a command
// the shell runs itself, so none reaches the session's commands.
#[test]
fn shell_command_names_are_run_by_the_shell() {
    let mut out = Vec::new();
    let mut printer = Printer::new(&mut out);
    let mut shell = Shell::default();
    for name in SHELL_COMMANDS.iter().flat_map(|command| command.names) {
        if let Err(ShellError::Command(error)) = shell.run_line(name, 1, &mut printer) {
            panic!("{name}: {error}");
        }
    }
}
