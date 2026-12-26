-- A Markdown link works as written in Obsidian and Quarto's web edition.
-- The single-document editions need the destination chapter's heading ID.
function Link(link)
  if not (FORMAT:match('epub') or FORMAT == 'latex') then return end
  local file = link.target:match('^([%w%-%/]+%.md)$')
  if not file then return end
  if not file:find('/') and file ~= 'index.md' then file = 'chapters/' .. file end
  local source = assert(io.open(quarto.project.directory .. '/' .. file, 'r'))
  local heading = source:read('*l')
  source:close()
  local chapter = pandoc.read(heading, 'markdown').blocks[1]
  assert(chapter and chapter.t == 'Header', 'Expected a chapter heading in ' .. file)
  link.target = '#' .. chapter.identifier
  return link
end

-- Allow long C identifiers to wrap at underscores in the printed edition.
function Code(code)
  if FORMAT == 'latex' and code.text:match('^crpx_[%w_()]+$') then
    local name = code.text:gsub('_', '\\_\\allowbreak{}')
    return pandoc.RawInline('latex', '\\texttt{' .. name .. '}')
  end
end
