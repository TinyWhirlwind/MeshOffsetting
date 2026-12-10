#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace meshoffsetting
{
    struct BatchReportRow
    {
        std::string inputName;
        std::string status;
        std::string outputName;
        std::string reason;
        std::optional<int> intersectingFacePairCount;
    };

    namespace batch_report
    {
        inline void WriteTextCell(std::ostream& xml, char column, std::size_t row, std::string_view value)
        {
            xml << "<c r=\"" << column << row << "\" t=\"inlineStr\"><is><t xml:space=\"preserve\">";
            for (const unsigned char ch : value)
            {
                switch (ch)
                {
                case '&': xml << "&amp;"; break;
                case '<': xml << "&lt;"; break;
                case '>': xml << "&gt;"; break;
                default:
                    if (ch >= 32 || ch == '\t' || ch == '\r' || ch == '\n')
                        xml.put(static_cast<char>(ch));
                    break;
                }
            }
            xml << "</t></is></c>";
        }

        struct ZipEntry
        {
            std::string_view name;
            std::string_view contents;
            std::uint32_t offset = 0;
            std::uint32_t crc = 0;
        };

        inline void WriteLE(std::ostream& file, std::uint32_t value, int bytes)
        {
            for (int i = 0; i < bytes; ++i)
                file.put(static_cast<char>((value >> (8 * i)) & 0xff));
        }

        inline std::uint32_t Crc32(std::string_view data)
        {
            std::uint32_t crc = 0xffffffffu;
            for (const unsigned char byte : data)
            {
                crc ^= byte;
                for (int bit = 0; bit < 8; ++bit)
                    crc = (crc >> 1) ^ ((crc & 1u) ? 0xedb88320u : 0u);
            }
            return ~crc;
        }

        inline std::uint32_t ZipOffset(std::ostream& file)
        {
            const std::streamoff position = file.tellp();
            if (position < 0 || position > std::numeric_limits<std::uint32_t>::max())
                throw std::runtime_error("Excel report cannot be written or exceeds the ZIP size limit.");
            return static_cast<std::uint32_t>(position);
        }

        inline void WriteZipEntryFields(std::ostream& file, const ZipEntry& entry)
        {
            WriteLE(file, 20, 2);            // ZIP version needed.
            WriteLE(file, 0, 4);             // Flags and compression method (stored).
            WriteLE(file, 0x00210000u, 4);   // DOS time and date (1980-01-01).
            WriteLE(file, entry.crc, 4);
            const auto size = static_cast<std::uint32_t>(entry.contents.size());
            WriteLE(file, size, 4);
            WriteLE(file, size, 4);
            WriteLE(file, static_cast<std::uint32_t>(entry.name.size()), 2);
            WriteLE(file, 0, 2);             // No extra data.
        }

        inline void WriteWorkbookZip(const std::filesystem::path& path, std::array<ZipEntry, 5> entries)
        {
            std::ofstream file(path, std::ios::binary);
            if (!file)
                throw std::runtime_error("Cannot open the Excel report for writing.");

            for (auto& entry : entries)
            {
                if (entry.contents.size() > std::numeric_limits<std::uint32_t>::max())
                    throw std::runtime_error("Excel report exceeds the ZIP size limit.");
                entry.offset = ZipOffset(file);
                entry.crc = Crc32(entry.contents);
                WriteLE(file, 0x04034b50u, 4); // Local file header.
                WriteZipEntryFields(file, entry);
                file << entry.name << entry.contents;
            }

            const auto directoryOffset = ZipOffset(file);
            for (const auto& entry : entries)
            {
                WriteLE(file, 0x02014b50u, 4); // Central directory entry.
                WriteLE(file, 20, 2);          // ZIP version used by the writer.
                WriteZipEntryFields(file, entry);
                WriteLE(file, 0, 4);           // No comment, disk 0.
                WriteLE(file, 0, 2);           // Internal attributes.
                WriteLE(file, 0, 4);           // External attributes.
                WriteLE(file, entry.offset, 4);
                file << entry.name;
            }
            const auto directorySize = ZipOffset(file) - directoryOffset;
            WriteLE(file, 0x06054b50u, 4);     // End of central directory.
            WriteLE(file, 0, 4);               // Single disk.
            WriteLE(file, static_cast<std::uint32_t>(entries.size()), 2);
            WriteLE(file, static_cast<std::uint32_t>(entries.size()), 2);
            WriteLE(file, directorySize, 4);
            WriteLE(file, directoryOffset, 4);
            WriteLE(file, 0, 2);               // No archive comment.

            file.close();
            if (!file)
                throw std::runtime_error("Failed to write the Excel report.");
        }
    }

    inline void WriteBatchReport(const std::filesystem::path& path, const std::vector<BatchReportRow>& rows)
    {
        std::ostringstream sheet;
        sheet << R"(<?xml version="1.0" encoding="UTF-8"?>)"
              << R"(<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">)"
              << R"(<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>)"
              << R"(<cols><col min="1" max="1" width="35" customWidth="1"/><col min="2" max="2" width="14" customWidth="1"/>)"
              << R"(<col min="3" max="3" width="40" customWidth="1"/><col min="4" max="4" width="85" customWidth="1"/>)"
              << R"(<col min="5" max="5" width="28" customWidth="1"/></cols><sheetData>)";

        const std::array<std::string_view, 5> headers{
            "Input OBJ", "Status", "Output OBJ", "Reason", "Intersecting Face Pairs"
        };
        std::size_t rowNumber = 1;
        sheet << R"(<row r="1">)";
        for (std::size_t column = 0; column < headers.size(); ++column)
            batch_report::WriteTextCell(sheet, static_cast<char>('A' + column), rowNumber, headers[column]);
        sheet << "</row>";

        for (const auto& row : rows)
        {
            ++rowNumber;
            sheet << "<row r=\"" << rowNumber << "\">";
            batch_report::WriteTextCell(sheet, 'A', rowNumber, row.inputName);
            batch_report::WriteTextCell(sheet, 'B', rowNumber, row.status);
            batch_report::WriteTextCell(sheet, 'C', rowNumber, row.outputName);
            batch_report::WriteTextCell(sheet, 'D', rowNumber, row.reason);
            if (row.intersectingFacePairCount)
                sheet << "<c r=\"E" << rowNumber << "\"><v>" << *row.intersectingFacePairCount << "</v></c>";
            sheet << "</row>";
        }

        sheet << "</sheetData><autoFilter ref=\"A1:E" << rowNumber << "\"/></worksheet>";
        const std::string sheetXml = sheet.str();
        auto temporary = path;
        temporary += ".tmp";

        try
        {
            batch_report::WriteWorkbookZip(temporary, {{
                { "[Content_Types].xml", R"(<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
</Types>)" },
                { "_rels/.rels", R"(<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>)" },
                { "xl/workbook.xml", R"(<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
<bookViews><workbookView/></bookViews><sheets><sheet name="Results" sheetId="1" r:id="rId1"/></sheets>
</workbook>)" },
                { "xl/_rels/workbook.xml.rels", R"(<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
</Relationships>)" },
                { "xl/worksheets/sheet1.xml", sheetXml }
            }});
            std::filesystem::rename(temporary, path);
        }
        catch (...)
        {
            std::error_code ignored;
            std::filesystem::remove(temporary, ignored);
            throw;
        }
    }
}
