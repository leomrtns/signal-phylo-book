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

-- Keep the caption, cross-reference and alt text together in both themes.
function Image(image)
  if FORMAT ~= 'html' then return end
  local prefix, name = image.src:match('^([./]*)figures/([^/]+%.png)$')
  if not name then return end
  local path = 'figures/dark/' .. name
  local source = io.open(quarto.project.directory .. '/' .. path, 'rb')
  if not source then
    quarto.log.warning('Missing ' .. path .. '. Using the light figure in both modes.')
    return
  end
  source:close()
  local dark = image:clone()
  dark.src = prefix .. path
  dark.classes:insert('dark-content')
  image.classes:insert('light-content')
  return { image, dark }
end

-- Keep the two plain-text trees on the same PDF page. In the EPUB they
-- follow one another at full width. The web layout responds to the viewport.
function Div(div)
  if FORMAT ~= 'latex' or not div.classes:includes('tree-pair') then return end
  local half = [=[\begin{minipage}[t]{.48\linewidth}]=]
  local finish = [=[\end{minipage}]=]
  return {
    pandoc.RawBlock('latex', '\\noindent' .. half),
    div.content[1],
    pandoc.RawBlock('latex', finish .. '\\hfill' .. half),
    div.content[2],
    pandoc.RawBlock('latex', finish)
  }
end
