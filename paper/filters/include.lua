-- Replace a fenced code block of class "include" with the Markdown files it lists, one path per line,
-- relative to paper/. Used for the tables that scripts/49_descriptor_tables.py writes.
function CodeBlock(el)
  if not el.classes:includes("include") then return nil end
  local blocks = pandoc.List()
  for path in el.text:gmatch("[^\n]+") do
    local fh = assert(io.open(path, "r"), "cannot open " .. path)
    local text = fh:read("a")
    fh:close()
    blocks:extend(pandoc.read(text, "markdown").blocks)
  end
  return blocks
end
