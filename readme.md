# PyGamut

`PyGamut` is a Python-based utility tool designed for analyzing, processing, and evaluating display/color gamuts, color accuracy, or image color distributions. The repository includes executable packaging scripts for Windows deployment and a VS Code workspace configuration.

---

## Features

- **Gamut Analysis**: Core analysis module (`gamut_analyzer.py`) for processing color data.
- **Standalone Executable**: Build script (`build_exe.bat`) provided to package the Python application into a standalone Windows binary (`.exe`).

---

## Repository Structure

```
pygamut/
├── gamut_analyzer.py          # Main entry point and analysis logic
├── build_exe.bat              # Batch script to build executable via PyInstaller or cx_Freeze
├── Ilitek_256x256.ico         # Application icon file
├── requirements.txt           # Python library dependencies
└── .gitignore                 # Git ignore rules for build artifacts and temporary files
```

---

## Requirements & Prerequisites

- **Python**: 3.8 or higher recommended
- **OS**: Windows (required for running `build_exe.bat`)

---

## Installation & Setup

1. **Clone the Repository**
   ```bash
   git clone https://github.com/your-username/pygamut.git
   cd pygamut
   ```

2. **Create a Virtual Environment (Optional but recommended)**
   ```bash
   python -m venv venv
   # On Windows (Command Prompt)
   venv\Scripts\activate
   # On PowerShell
   .\venv\Scripts\Activate.ps1
   ```

3. **Install Dependencies**
   ```bash
   pip install -r requirements.txt
   ```

---

## Usage

### Running from Source
Run the primary script directly with Python:
```bash
python gamut_analyzer.py
```

### Building the Executable (.exe)
To package the application into a standalone Windows binary:
1. Ensure `PyInstaller` (or the build tool configured in `build_exe.bat`) is installed.
2. Run the build script in Windows Command Prompt:
   ```cmd
   build_exe.bat
   ```
3. The executable output will be generated inside the output build folder (e.g., `dist/`).

---

## License

This project is licensed under the [MIT License](LICENSE) (or specify your license here).
