# Installing the VHH tool box on your own computer

A step-by-step guide for people who have never installed Python and have
never typed a command. If you can copy and paste, you can do this.

**Do you need this at all?** The VHH tool box runs online at
<https://vhh-tools-app.org>, with nothing to install. Install it on your own
computer only if your connection is too slow for the online version, or if
you want to use it without internet.

**What you need**

- A computer with Windows 10 or 11, or a Mac.
- An internet connection for the installation, once. About 150 MB is
  downloaded for the app's packages, plus Python itself.
- About 1 GB of free disk space.
- About 20 minutes the first time. After that, starting the app takes one
  command.
- On a Mac, your computer password (the one you type to install any program).
  On a computer managed by your institution you may not have the right to
  install programs; if a step below asks for an administrator, ask your IT
  department.

**How to read this guide.** Text in a grey box like this:

```
py -V:3.14 --version
```

is a **command**. You copy it exactly, paste it into a special window called
the terminal (step 2 explains), and press the **Enter** key. Each command is
followed by what you should see. If you see something else, go to
[When something goes wrong](#9-when-something-goes-wrong) at the end.

Where Windows and Mac differ, the guide says **Windows:** or **Mac:**. Do only
the part for your computer.

---

## 1. Download the app

1. Go to <https://github.com/TyrosinDuck/vhh-analyzer>.
2. Click the green **Code** button, then **Download ZIP**.
3. Unzip the file you just downloaded (`vhh-analyzer-main.zip`):
   - **Windows:** in your Downloads folder, **right-click** the file and
     choose **Extract All...**, then **Extract**. Do not just double-click
     it: Windows would show you the files inside the ZIP, but the app cannot
     run from there.
   - **Mac:** double-click the file in your Downloads folder.
4. You now have a folder called `vhh-analyzer-main`. Move it somewhere you
   will find it again, for instance your **Documents** folder. The app lives
   in that folder: do not delete it after installing.

Open the folder: you should see files called `app.py`, `requirements.txt`,
`README.md` and others. That is the right folder.

## 2. Open a terminal in the app's folder

The terminal is a window where you type commands instead of clicking. Every
computer has one. It looks old-fashioned, but nothing you do in this guide can
damage your computer.

**Windows:**

1. Open the `vhh-analyzer-main` folder in File Explorer (the folder window).
2. Click once in the **address bar** at the top of the window, the bar that
   shows the folder's path. The text turns blue.
3. Type `cmd` and press **Enter**.

A black window opens. Its last line ends with the folder's path and a `>`,
for instance `C:\Users\you\Documents\vhh-analyzer-main>`. That is the
terminal, already in the right folder.

**Mac:**

1. Press **Cmd + Space**, type `Terminal`, press **Enter**. A white or black
   window opens.
2. Type `cd` followed by **one space**. Do not press Enter yet.
3. Drag the `vhh-analyzer-main` folder from the Finder and drop it onto the
   terminal window. Its path appears after `cd `.
4. Now press **Enter**.

To check, type `ls` and press **Enter**: you should see `app.py`,
`requirements.txt` and the other files of the folder.

**Pasting a command:** **Windows:** Ctrl + V, or a right-click in the
window. **Mac:** Cmd + V. Then press **Enter**.

Keep this window open for the next steps.

## 3. Install Python 3.14

Python is the language the app is written in. The app needs **Python 3.14**
exactly, not an older or a newer version: its packages are pinned to the
versions the online app runs, which are made for 3.14. Having another
version of Python on your computer already is not a problem; this one is
installed beside it.

**Windows:**

1. Install the **Python Install Manager**, the official installer from the
   Python team. The simplest way is the Microsoft Store: open
   <https://apps.microsoft.com/detail/9NQ7512CXL7T> and click **Install**
   (or **Get**). It is also on <https://www.python.org/downloads/>.
2. **Close the terminal window and open a new one** as in step 2, so that it
   knows about the new program.
3. Paste this command and press **Enter**:

   ```
   py install 3.14
   ```

   It downloads and installs Python 3.14. The first time, it may ask you one
   or more questions, for instance whether to add a folder to your PATH:
   answer `y` (yes) and press **Enter**.
4. Check that it worked:

   ```
   py -V:3.14 --version
   ```

   You should see `Python 3.14.` followed by a number, for instance
   `Python 3.14.7`.

**Mac:**

1. Find out which kind of Mac you have: **Apple menu** (top left) >
   **About This Mac**. If you see **Chip: Apple M1** (or M2, M3...), you have
   an Apple chip. If you see **Processor: ... Intel**, you have an Intel Mac.
   Note it: it matters in step 4.
2. Go to <https://www.python.org/downloads/macos/>. Do not click the big
   yellow button at the top of python.org, which may give a newer version.
   On the macOS page, find the most recent line that starts with
   **Python 3.14.** (for instance "Python 3.14.7") and click the installer
   link under it (**Download macOS installer**, or on older entries
   **macOS 64-bit universal2 installer**). The same file works on Apple-chip
   and Intel Macs.
3. Open the downloaded `.pkg` file and click **Continue**, **Agree**,
   **Install**, entering your password when asked, until it says the
   installation was successful.
4. A Finder window opens on the **Python 3.14** folder of your Applications.
   Double-click the file **Install Certificates.command** in it. A terminal
   window opens; when it says **update complete**, close it. (If no Finder
   window opened, the folder is in **Applications** > **Python 3.14**.)
5. Back in your terminal, check that it worked:

   ```
   python3.14 --version
   ```

   You should see `Python 3.14.` followed by a number.

## 4. Install the app's packages (once)

The app uses other free programs, called packages. This command downloads and
installs them, at the exact versions the online app uses. It takes a few
minutes and prints a lot of text: that is normal.

**Windows:**

```
py -V:3.14 -m pip install -r requirements.txt
```

**Mac:**

```
python3.14 -m pip install -r requirements.in -c requirements.txt
```

It has worked when the last lines start with **Successfully installed**,
followed by a long list of names.

You may see lines in yellow or starting with **WARNING**, for instance that a
new version of pip is available, or that "the script streamlit is installed
in a folder which is not on PATH". Ignore them: the commands in this guide
are written so that they do not matter.

**Mac users:** if this step fails, see the first entries of
[When something goes wrong](#9-when-something-goes-wrong); Intel Macs need one
more step.

## 5. Start the app

**Windows:**

```
py -V:3.14 -m streamlit run app.py --server.address localhost
```

**Mac:**

```
python3.14 -m streamlit run app.py --server.address localhost
```

After a few seconds the terminal shows:

```
  You can now view your Streamlit app in your browser.

  URL: http://localhost:8501
```

Your browser does not open by itself. Open it (Firefox, Chrome, Edge,
Safari...) and type this in its address bar:

```
http://localhost:8501
```

The VHH tool box appears, the same as online. The first page can take a few
seconds longer than the next ones.

**Keep the terminal window open while you use the app.** It is the app
running. If you close it, the page in your browser stops working.

`localhost` means "this computer": the app is only reachable from your own
computer, not from the rest of the network, and nothing you analyse leaves
your computer.

## 6. Stop the app

Click in the terminal window and press **Ctrl + C** (also on a Mac: Ctrl, not
Cmd). Or simply close the terminal window. Then close the browser tab.

## 7. Start it again another day

Only two steps, nothing to install again:

1. Open a terminal in the app's folder, as in [step 2](#2-open-a-terminal-in-the-apps-folder).
2. Paste the command of [step 5](#5-start-the-app) and open
   `http://localhost:8501` in your browser.

You can keep a note of these two lines:

| | Start the app | Then open |
|---|---|---|
| Windows | `py -V:3.14 -m streamlit run app.py --server.address localhost` | `http://localhost:8501` |
| Mac | `python3.14 -m streamlit run app.py --server.address localhost` | `http://localhost:8501` |

## 8. Update to a new version

The version you have is written at the bottom of every page of the app.
To get a newer one:

1. Download and unzip the app again, as in [step 1](#1-download-the-app).
   Use the new folder and delete the old one.
2. Open a terminal in the new folder and run the command of
   [step 4](#4-install-the-apps-packages-once) again. If the packages have
   not changed, it finishes in seconds and says **Requirement already
   satisfied**.
3. Start the app as in [step 5](#5-start-the-app).

Python itself does not need to be installed again.

## 9. When something goes wrong

Find the message you see, or the closest one. If nothing here helps, write
to the author through
<https://github.com/TyrosinDuck/vhh-analyzer/issues> (a free GitHub account
is needed), with your system (Windows or Mac, Apple chip or Intel), the
command you typed, and a copy of the text in the terminal.

**Mac, step 4: an Apple window asks to install the "command line developer
tools", or the text ends with an error that mentions `clang`, `xcrun` or
"Failed to build".** One package has no ready-made version for your Mac and has to be
built. Click **Install** in Apple's window (or, if there is no window, type
`xcode-select --install` and press **Enter**), wait until it is done, which
takes several minutes, then run the command of step 4 again.

**Mac with an Intel processor, step 4 still fails after that.** Run this
instead:

```
python3.14 -m pip install --prefer-binary -r requirements.in
```

It installs ready-made versions that are slightly different from the online
app's. The app works the same; the line **Running on** at the bottom of its
pages says which versions you have. Mention it if you report a result.

**Windows: `'py' is not recognized as an internal or external command`.**
Python Install Manager is not installed, or the terminal was opened before
it was. Do step 3.1 again, then close the terminal and open a new one.

**Windows: typing a command opens the Microsoft Store.** Click **Start**,
type **Manage app execution aliases**, open it, and check that the switches
named **Python** are on. If they already are, switch them off and on again.
Then open a new terminal.

**Windows: an error saying that 3.14 is not installed, or telling you to
use `py install`. Mac: `command not found: python3.14`.** Python 3.14 is not
installed yet. Do
[step 3](#3-install-python-314) again. On Windows, `py install 3.14` is the
command that installs it.

**`No module named pip`.** Python was installed without its package
installer. Run this, then step 4 again:

- **Windows:** `py -V:3.14 -m ensurepip`
- **Mac:** `python3.14 -m ensurepip`

**`ERROR: Could not open requirements file: No such file or directory:
'requirements.txt'`.** The terminal is not in the app's folder. Close it and
do [step 2](#2-open-a-terminal-in-the-apps-folder) again, and check that the
folder you opened contains `requirements.txt` (and not a second
`vhh-analyzer-main` folder inside it: if it does, open that inner one).

**Step 4 stops with `Read timed out`, `Connection error` or similar.** The
connection was too slow or dropped. Run the same command again: what was
already downloaded is not downloaded twice.

**`No module named streamlit`.** Step 4 did not finish. Run it again and
check that it ends with **Successfully installed** or **Requirement already
satisfied**.

**`Port 8501 is already in use`, or the terminal shows another address,
such as `http://localhost:8502`.** The app is already running in another
terminal window, or another program uses that number. Use the address the
terminal shows, or close the other terminal window first.

**The browser says "This site can't be reached" or "Unable to connect".**
The terminal window was closed, or the app has not finished starting. Check
that the terminal is open and shows `URL: http://localhost:8501`, then reload
the page.

**The sidebar says that ANARCI is not available and the app uses the regex
annotator.** Expected, and not an error. ANARCI, one of the two methods
that number the residues of a VHH, needs a separate program that this guide
does not install, and that does not exist for Windows. The app uses its
other method instead and says so. In the app's manual, section 3.2 says how
to see which method is in use, and section 15 how the two differ.

## 10. Uninstall

1. Delete the `vhh-analyzer-main` folder.
2. If you no longer want Python 3.14:
   - **Windows:** in a terminal, `py uninstall 3.14`. To remove the
     Install Manager too, uninstall **Python Install Manager** like any
     other program (Settings > Apps).
   - **Mac:** Python's own instructions are in the **Python 3.14** folder of
     your **Applications** folder.

---

## For the curious: what these commands do

This section is not needed to use the app.

- `py -V:3.14` (Windows) and `python3.14` (Mac) name Python 3.14 explicitly.
  A plain `python` would run whatever version happens to be first on your
  computer, which may be an older one, or the one some other program
  installed.
- `-m pip` and `-m streamlit` run pip and Streamlit *through* that Python.
  The short forms, `pip install ...` and `streamlit run ...`, which the
  README gives, only work if their folder is on your PATH, and when they
  work they may belong to another Python. The `-m` form avoids both
  problems, which is why the PATH warnings of step 4 can be ignored.
- `requirements.txt` lists every package the app needs, each at the exact
  version the online app runs (the "lockfile"). On Windows it is installed as
  it is.
- On a Mac, `-r requirements.in -c requirements.txt` installs the same
  versions, but only the packages a Mac needs. The lockfile is built on
  Linux and includes `watchdog`, which Streamlit uses on Linux and Windows
  only and which, measured on 2026-12-10, has no ready-made version for
  Python 3.14 on a Mac: `pip install -r requirements.txt` would try to build
  it, which needs Apple's developer tools. Biopython 1.88 has no ready-made
  version for Intel Macs either, hence the extra step for those.
- `--server.address localhost` makes the app answer only to your own
  computer. Without it, it would also answer to other computers on the same
  network, and Windows or macOS would ask whether to allow that.
- On Windows, Python and the packages are installed in your user account
  only. On a Mac, the python.org installer puts Python where every user of
  the Mac can use it, which is why it asks for your password; the packages
  go with it.

Developers who prefer a virtual environment, conda or Docker will find those
routes in `README.md`.
