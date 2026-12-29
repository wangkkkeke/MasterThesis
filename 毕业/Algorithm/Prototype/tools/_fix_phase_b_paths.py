"""Fix OUT_DIR path concatenation in phase_b driver."""
from pathlib import Path
import re

p = Path(__file__).resolve().parents[1] / "driver" / "driver_br2_projection_phase_b.c"
t = p.read_text(encoding="utf-8")

helper = '''
static char g_path_buf[640];

static const char *out_subpath(const char *rel)
{
    snprintf(g_path_buf, sizeof(g_path_buf), "%s%s", g_out_dir, rel);
    return g_path_buf;
}

'''

if "out_subpath" not in t:
    t = t.replace("static char g_out_dir[512]", helper + "static char g_out_dir[512]")

# fix ensure_dirs snprintf strings
t = t.replace(
    'snprintf(cmd, sizeof(cmd), "if not exist "%s" mkdir "%s"", OUT_DIR, OUT_DIR);',
    'snprintf(cmd, sizeof(cmd), "if not exist \\"%s\\" mkdir \\"%s\\"", OUT_DIR, OUT_DIR);',
)
t = t.replace('"if not exist "%s\\\\report" mkdir "%s\\\\report""', '"if not exist \\"%s\\\\report\\" mkdir \\"%s\\\\report\\""')
t = t.replace('"if not exist "%s\\\\curve" mkdir "%s\\\\curve""', '"if not exist \\"%s\\\\curve\\" mkdir \\"%s\\\\curve\\""')
t = t.replace('"if not exist "%s\\\\vtk" mkdir "%s\\\\vtk""', '"if not exist \\"%s\\\\vtk\\" mkdir \\"%s\\\\vtk\\""')
t = t.replace('"if not exist "%s\\\\events" mkdir "%s\\\\events""', '"if not exist \\"%s\\\\events\\" mkdir \\"%s\\\\events\\""')

# Replace OUT_DIR "/..." with out_subpath("/...")
t = re.sub(r'OUT_DIR\s+"([^"]+)"', r'out_subpath("\1")', t)

p.write_text(t, encoding="utf-8")
print("fixed paths")
