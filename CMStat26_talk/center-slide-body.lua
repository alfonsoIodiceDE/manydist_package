function Pandoc(doc)
  local blocks = pandoc.Blocks({})
  local body
  local notes

  local function finish_slide()
    if not body then
      return
    end
    if #body > 0 then
      blocks:insert(pandoc.Div(body, pandoc.Attr("", {"slide-body"})))
    end
    blocks:extend(notes)
    body = nil
  end

  for _, block in ipairs(doc.blocks) do
    if (block.t == "Header" and block.level <= 2) or block.t == "HorizontalRule" then
      finish_slide()
      blocks:insert(block)
      if block.t == "Header" and block.level == 2 and not block.classes:includes("scrollable") then
        body = pandoc.Blocks({})
        notes = pandoc.Blocks({})
      end
    elseif not body then
      blocks:insert(block)
    elseif block.t == "Div" and block.classes:includes("notes") then
      notes:insert(block)
    else
      body:insert(block)
    end
  end
  finish_slide()

  doc.blocks = blocks
  return doc
end
